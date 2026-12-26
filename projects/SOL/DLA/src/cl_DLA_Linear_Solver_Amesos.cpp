/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_DLA_Linear_Solver_Amesos.cpp
 *
 */

#include "cl_DLA_Linear_Solver_Amesos.hpp"
#include "cl_DLA_Linear_Problem.hpp"
#include "cl_SOL_Dist_Vector.hpp"
#include "cl_SOL_Dist_Matrix.hpp"

#include "Amesos_Umfpack.h"

#include "cl_Tracer.hpp"
#include "cl_Communication_Tools.hpp"

using namespace moris;
using namespace dla;

//-----------------------------------------------------------------------------

Linear_Solver_Amesos::Linear_Solver_Amesos(
        const moris::Parameter_List& aParameterlist )
        : Linear_Solver_Algorithm_Trilinos( aParameterlist )
{
    // boolean for symbolic factorization after first solve
    mIsPastFirstSolve = false;
}

//-----------------------------------------------------------------------------

Linear_Solver_Amesos::Linear_Solver_Amesos( Linear_Problem* aLinearSystem )
        : Linear_Solver_Algorithm_Trilinos( prm::create_linear_algorithm_parameter_list_amesos() )
{
    // boolean for symbolic factorization after first solve
    mIsPastFirstSolve = false;
}

//-----------------------------------------------------------------------------

Linear_Solver_Amesos::~Linear_Solver_Amesos()
{
    delete mAmesosSolver;
    mAmesosSolver = nullptr;
}

//-----------------------------------------------------------------------------

sint Linear_Solver_Amesos::check_solver_status( sint aStatus, const char* aPhase )
{
    // Native failures can be reported only by the rank performing factorization.
    // All ranks must leave together before the manager enters another backend.
    if ( max_all( static_cast< sint >( aStatus != 0 ) ) == 0 )
    {
        return 0;
    }

    MORIS_LOG_INFO( "Amesos %s failed; local status = %i.", aPhase, aStatus );
    delete mAmesosSolver;
    mAmesosSolver     = nullptr;
    mIsPastFirstSolve = false;
    return 1;
}

//-----------------------------------------------------------------------------

moris::sint
Linear_Solver_Amesos::solve_linear_system()
{
    Tracer tTracer( "LinearSolver", "Amesos", "Solve" );

    sint error = 0;

    moris::real startSolTime     = 0.0;
    moris::real startSymFactTime = 0.0;
    moris::real startNumFactTime = 0.0;

    // Get timing info
    Teuchos::ParameterList timingsList;

    // Perform symbolic factorization
    if ( !mParameterList.get< bool >( "symbolic_factorization" ) || !mIsPastFirstSolve )
    {
        error = this->check_solver_status( mAmesosSolver->SymbolicFactorization(), "symbolic factorization" );
        if ( error != 0 )
        {
            return error;
        }
    }

    // Perform numeric factorization
    error = this->check_solver_status( mAmesosSolver->NumericFactorization(), "numeric factorization" );
    if ( error != 0 )
    {
        return error;
    }

    // Solve linear system
    error = this->check_solver_status( mAmesosSolver->Solve(), "solve" );
    if ( error != 0 )
    {
        return error;
    }

    mIsPastFirstSolve = true;

    // Get chosen times from solver
    mAmesosSolver->GetTiming( timingsList );

    const moris::real endSolTime     = Teuchos::getParameter< moris::real >( timingsList, "Total solve time" );
    const moris::real endSymFactTime = ( mAmesosSolver->NumSymbolicFact() > 0 ) ? Teuchos::getParameter< moris::real >( timingsList, "Total symbolic factorization time" ) : 0.0;
    const moris::real endNumFactTime = ( mAmesosSolver->NumNumericFact() > 0 ) ? Teuchos::getParameter< moris::real >( timingsList, "Total numeric factorization time" ) : 0.0;

    mSolTime     = endSolTime - startSolTime;
    mSymFactTime = endSymFactTime - startSymFactTime;
    mNumFactTime = endNumFactTime - startNumFactTime;

    delete mAmesosSolver;
    mAmesosSolver = nullptr;

    return error;
}

//-----------------------------------------------------------------------------

moris::sint
Linear_Solver_Amesos::solve_linear_system(
        Linear_Problem*   aLinearSystem,
        const moris::sint aIter )
{
    Tracer tTracer( "LinearSolver", "Amesos", "Solve" );

    mLinearSystem = aLinearSystem;

    mEpetraProblem.SetOperator( aLinearSystem->get_matrix()->get_matrix() );
    mEpetraProblem.SetRHS( dynamic_cast< Vector_Epetra* >( aLinearSystem->get_solver_RHS() )->get_epetra_vector() );
    mEpetraProblem.SetLHS( dynamic_cast< Vector_Epetra* >( aLinearSystem->get_free_solver_LHS() )->get_epetra_vector() );

    Amesos tAmesosFactory;

    std::string tSolverType = mParameterList.get< std::string >( "Solver_Type" );

    mAmesosSolver = tAmesosFactory.Create( tSolverType, mEpetraProblem );

    MORIS_ERROR( mAmesosSolver,
            "Linear_Solver_Amesos::solve_linear_system - solver not implemented" );

    sint error = 0;

    moris::real startSolTime     = 0.0;
    moris::real startSymFactTime = 0.0;
    moris::real startNumFactTime = 0.0;

    // Set native Amesos options
    this->set_solver_internal_parameters();

    // Get timing info
    Teuchos::ParameterList timingsList;

    // Each call currently creates a new native solver, so symbolic setup is required.
    error = this->check_solver_status( mAmesosSolver->SymbolicFactorization(), "symbolic factorization" );
    if ( error != 0 )
    {
        return error;
    }

    // Perform numeric factorization // FIXME only if values of matrix change
    error = this->check_solver_status( mAmesosSolver->NumericFactorization(), "numeric factorization" );
    if ( error != 0 )
    {
        return error;
    }

    // Solve linear system
    error = this->check_solver_status( mAmesosSolver->Solve(), "solve" );
    if ( error != 0 )
    {
        return error;
    }

    // compute exact residuals
    if ( mParameterList.get< bool >( "ComputeTrueResidual" ) )
    {
        Matrix< DDRMat > tRelativeResidualNorm = aLinearSystem->compute_residual_of_linear_system();

        for ( uint i = 0; i < tRelativeResidualNorm.numel(); i++ )
        {
            MORIS_LOG_SPEC( "LinearResidualNorm_RHS_" + std::to_string( i ), tRelativeResidualNorm( i ) );
        }
    }

    // Set flag
    mIsPastFirstSolve = true;

    // Get chosen times from solver
    mAmesosSolver->GetTiming( timingsList );

    // Compute condition number
    if ( tSolverType == "Amesos_Umfpack" && mParameterList.get< bool >( "ComputeConditionNumber" ) )
    {
        real tConditionNumber = reinterpret_cast< Amesos_Umfpack* >( mAmesosSolver )->GetRcond();

        MORIS_LOG_SPEC( "Condition Number of Operator: ", 1.0 / tConditionNumber );
    }

    const moris::real endSolTime = Teuchos::getParameter< moris::real >( timingsList, "Total solve time" );

    const moris::real endSymFactTime = ( mAmesosSolver->NumSymbolicFact() > 0 ) ? Teuchos::getParameter< moris::real >( timingsList, "Total symbolic factorization time" ) : 0.0;
    const moris::real endNumFactTime = ( mAmesosSolver->NumNumericFact() > 0 ) ? Teuchos::getParameter< moris::real >( timingsList, "Total numeric factorization time" ) : 0.0;

    mSolTime     = endSolTime - startSolTime;
    mSymFactTime = endSymFactTime - startSymFactTime;
    mNumFactTime = endNumFactTime - startNumFactTime;

    delete mAmesosSolver;
    mAmesosSolver = nullptr;

    return error;
}

//-----------------------------------------------------------------------------

void Linear_Solver_Amesos::set_solver_internal_parameters()
{
    // Initialize parameter list
    Teuchos::ParameterList params;

    if ( mParameterList.get< moris::real >( "RcondThreshold" ) != -1.0 )
    {
        params.set( "RcondThreshold", mParameterList.get< moris::real >( "RcondThreshold" ) );
    }

    if ( mParameterList.get< moris::sint >( "OutputLevel" ) != INT_MAX )
    {
        params.set( "OutputLevel", mParameterList.get< moris::sint >( "OutputLevel" ) );
    }

    if ( mParameterList.get< moris::sint >( "DebugLevel" ) != INT_MAX )
    {
        params.set( "DebugLevel", mParameterList.get< moris::sint >( "DebugLevel" ) );
    }

    params.set( "PrintStatus", mParameterList.get< bool >( "PrintStatus" ) );
    params.set( "PrintTiming", mParameterList.get< bool >( "PrintTiming" ) );
    params.set( "ComputeVectorNorms", mParameterList.get< bool >( "ComputeVectorNorms" ) );
    params.set( "ComputeTrueResidual", mParameterList.get< bool >( "ComputeTrueResidual" ) );
    params.set( "Reindex", mParameterList.get< bool >( "Reindex" ) );
    params.set( "Refactorize", mParameterList.get< bool >( "Refactorize" ) );
    params.set( "AddZeroToDiag", mParameterList.get< bool >( "AddZeroToDiag" ) );

    std::string tSolverType = mParameterList.get< std::string >( "Solver_Type" );

    // Create a parameter sub list for MUMPS solver
    if ( tSolverType == "Amesos_Mumps" )
    {
#ifdef MORIS_USE_MUMPS
        // Increase memory allocation to 200% at a time (default = 20%)
        params.sublist( "mumps" ).set( "ICNTL(14)", 200 );
#else
        MORIS_ERROR( false,
                "Linear_Solver_Amesos::set_solver_internal_parameters - MORIS installed without support for MUMPS" );
#endif
    }

    // Create a parameter sublist for PARDISO solver
    //    const char* tSolverType1 = "Amesos_Pardiso";
    ////    if ( mParameterList.get< const char * >( "solver_type" ) == tSolverType1 )
    //    if ( "Amesos_Pardiso" == tSolverType1 )
    // {
    //        params.sublist( "Pardiso" ).set( "Use (non-)symmetric scaling vectors", static_cast<int>(1) );
    //        params.sublist( "Pardiso" ).set( "Use (non-)symmetric matchings"      , static_cast<int>(1) );
    //        if (aUseTranspose)
    //        {
    //            params.sublist("Pardiso").set("Solve transposed",static_cast<int>(1) );
    //        }
    //        else
    //        {
    //            params.sublist( "Pardiso" ).set( "Solve transposed", static_cast<int>(0) );
    //        }
    //}

    // Set AMESOS solver parameter list
    mAmesosSolver->SetParameters( params );
}
