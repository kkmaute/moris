/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_DLA_Linear_Solver.cpp
 *
 */
#include "cl_DLA_Linear_Solver.hpp"

#include <utility>

#include "cl_DLA_Solver_Factory.hpp"
#include "cl_DLA_Linear_Solver_Aztec.hpp"
#include "cl_DLA_Linear_Problem.hpp"
#include "cl_SOL_Enums.hpp"
#include "cl_SOL_Dist_Vector.hpp"

#include "cl_Communication_Tools.hpp"

#include "HDF5_Tools.hpp"

#include "cl_Logger.hpp"
#include "cl_Tracer.hpp"

#include "cl_Stopwatch.hpp"    //CHR/src

using namespace moris;
using namespace dla;

namespace
{
    sint collective_solve_status( sint aStatus )
    {
        // Preserve the local backend code; ranks that only observe a remote
        // failure return a generic failure and enter the same fallback branch.
        const bool tFailed = max_all( static_cast< sint >( aStatus != 0 ) ) != 0;
        return tFailed && aStatus == 0 ? 1 : aStatus;
    }

    //--------------------------------------------------------------------------------------------------

    // Collective; must only be called if the collective status is nonzero.
    bool collective_iteration_limit( sint aLocalStatus, bool aReachedLimit )
    {
        // A breakdown on any rank outweighs iteration limits on the others.
        const bool tHardFailure = aLocalStatus != 0 && !aReachedLimit;
        return max_all( static_cast< sint >( tHardFailure ) ) == 0;
    }
}    // namespace

//--------------------------------------------------------------------------------------------------

Linear_Solver::Linear_Solver(
        const Parameter_List& aParameterList )
        : mParameterListLinearSolver( aParameterList )
{
}

//--------------------------------------------------------------------------------------------------
void Linear_Solver::set_linear_algorithm( const std::shared_ptr< Linear_Solver_Algorithm >& aLinSolverAlgorithm )
{
    if ( mCallCounter == 0 )
    {
        // removes all elements from the Cell and destroy them
        mLinearSolverList.clear();

        // Resize the Cell to size = 1
        mLinearSolverList.resize( 1 );

        // Set linear solver on first entry
        mLinearSolverList( 0 ) = aLinSolverAlgorithm;
    }
    else
    {
        // set nonlinear solver on next entry
        mLinearSolverList.push_back( aLinSolverAlgorithm );
    }

    mCallCounter = mCallCounter + 1;
}

//-------------------------------------------------------------------------------------------------------
void Linear_Solver::set_linear_algorithm(
        const moris::uint                          aListEntry,
        std::shared_ptr< Linear_Solver_Algorithm > aLinSolverAlgorithm )
{
    // Check if list is smaller than given entry
    if ( aListEntry >= mLinearSolverList.size() )
    {
        // Resize to new entry value and set nullptr on new entries
        mLinearSolverList.resize( aListEntry + 1, nullptr );
    }
    // Set linear solver on entry
    mLinearSolverList( aListEntry ) = std::move( aLinSolverAlgorithm );
}

//-------------------------------------------------------------------------------------------------------
void Linear_Solver::solver_linear_system(
        dla::Linear_Problem* aLinearProblem,
        const moris::sint    aIter )
{
    Tracer tTracer( "LinearSolver", LOGGER_NON_SPECIFIC_ENTITY_TYPE, "Solve" );

    moris::sint tErrorStatus        = 0;
    moris::sint tTryRestartOnFailIt = 1;

    mLastSolveStatus       = 0;
    mReachedIterationLimit = false;

    MORIS_ERROR( !mLinearSolverList.empty() && mLinearSolverList( 0 ) != nullptr,
            "Linear_Solver::solver_linear_system - No primary algorithm configured." );

    moris::sint tMaxNumLinRestarts =
            mParameterListLinearSolver.get< moris::sint >( "DLA_max_lin_solver_restarts" );

    std::string tRHSMatrixType = mParameterListLinearSolver.get< std::string >( "RHS_Matrix_Type" );
    aLinearProblem->set_rhs_matrix_type( tRHSMatrixType );

    const std::string tOutputName = this->get_LHS_output_filename();
    if ( !tOutputName.empty() )
    {
        Matrix< DDRMat > tInitialGuess;
        aLinearProblem->get_free_solver_LHS()->extract_copy( tInitialGuess );

        const std::string tPath = tOutputName + ".hdf5";
        MORIS_LOG_INFO( "Save LHS to file: %s ", tPath.c_str() );
        hid_t  tFileID = create_hdf5_file( tPath );
        herr_t tStatus = 0;
        save_matrix_to_hdf5_file( tFileID, "init_guess", tInitialGuess, tStatus );
        close_hdf5_file( tFileID );
    }

    // Keep the local status, since the collective one hides which ranks failed themselves
    moris::sint tLocalStatus    = mLinearSolverList( 0 )->solve_linear_system( aLinearProblem, aIter );
    uint        tFinalAlgorithm = 0;

    tErrorStatus = collective_solve_status( tLocalStatus );

    // Restart the linear solver using the current solution as an initial guess if the previous linear solve failed
    while ( tErrorStatus != 0 && tTryRestartOnFailIt <= tMaxNumLinRestarts
            && tTryRestartOnFailIt < static_cast< sint >( mLinearSolverList.size() ) )
    {
        MORIS_ERROR( mLinearSolverList( tTryRestartOnFailIt ) != nullptr,
                "Linear_Solver::solver_linear_system - Fallback algorithm is not configured." );

        // Compute current solution vector norm
        Vector< moris::real > tSolVecNorm = aLinearProblem->get_free_solver_LHS()->vec_norm2();

        MORIS_LOG( " ... Previous linear solve failed. Trying restart %i of %i, using current solution with SolVecNorm = %5.15e as an initial guess. ",
                tTryRestartOnFailIt,
                tMaxNumLinRestarts,
                tSolVecNorm( 0 ) );

        // Re-solve scaled linear system with current solution as an initial guess
        tLocalStatus    = mLinearSolverList( tTryRestartOnFailIt )->solve_linear_system( aLinearProblem, aIter );
        tFinalAlgorithm = tTryRestartOnFailIt;

        tErrorStatus = collective_solve_status( tLocalStatus );

        // Iterate TryRestartOnFailIt counter
        tTryRestartOnFailIt = tTryRestartOnFailIt + 1;
    }

    // Record the correction returned by the final solver attempt.
    if ( !tOutputName.empty() )
    {
        Matrix< DDRMat > tUpdate;
        aLinearProblem->get_free_solver_LHS()->extract_copy( tUpdate );

        hid_t  tFileID = open_hdf5_file( tOutputName + ".hdf5" );
        herr_t tStatus = 0;
        save_matrix_to_hdf5_file( tFileID, "update", tUpdate, tStatus );
        close_hdf5_file( tFileID );
    }

    mLastSolveStatus = tErrorStatus;

    if ( tErrorStatus != 0 )
    {
        mReachedIterationLimit = collective_iteration_limit( tLocalStatus, mLinearSolverList( tFinalAlgorithm )->reached_iteration_limit() );

        MORIS_LOG( " " );
        MORIS_LOG( "Linear Solver status absolute value = %i", tErrorStatus );
        MORIS_LOG( "Linear Solver did not exit with status 0!" );
    }

    if ( !mParameterListLinearSolver.get< std::string >( "DLA_prec_operator_condition_number_with_moris" ).empty() )
    {
        mLinearSolverList( 0 )->compute_preconditioned_operator_condition_number_with_moris( mParameterListLinearSolver.get< std::string >( "DLA_prec_operator_condition_number_with_moris" ) );
    }

    // write out condition numbers of the matrix with and without preconditioner
    if ( !mParameterListLinearSolver.get< std::string >( "DLA_operator_condition_number_with_moris" ).empty() )
    {
        mLinearSolverList( 0 )->compute_operator_condition_number_with_moris( mParameterListLinearSolver.get< std::string >( "DLA_operator_condition_number_with_moris" ) );
    }
}
