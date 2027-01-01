/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_NLA_Newton_Solver.cpp
 *
 */
#include <ctime>

#include "cl_NLA_Newton_Solver.hpp"

#include "cl_NLA_Convergence.hpp"
#include "cl_NLA_Nonlinear_Solver.hpp"
#include "cl_NLA_Solver_Relaxation.hpp"
#include "cl_NLA_Solver_Load_Control.hpp"

#include "cl_SOL_Matrix_Vector_Factory.hpp"
#include "cl_SOL_Enums.hpp"
#include "cl_SOL_Dist_Vector.hpp"

#include "cl_DLA_Linear_Solver_Algorithm.hpp"
#include "cl_DLA_Solver_Interface.hpp"
#include "cl_DLA_Linear_Solver.hpp"
#include "cl_DLA_Linear_Problem.hpp"

#include "cl_Communication_Tools.hpp"

// Logging package
#include "cl_Logger.hpp"
#include "cl_Tracer.hpp"
#include "cl_NLA_Solver_Nonconformal_Remapping.hpp"

using namespace moris;
using namespace NLA;
using namespace dla;

//--------------------------------------------------------------------------------------------------------------------------

Newton_Solver::Newton_Solver( const Parameter_List& aParameterlist )
        : Nonlinear_Algorithm( aParameterlist )
{
}

//--------------------------------------------------------------------------------------------------------------------------

Newton_Solver::Newton_Solver( dla::Linear_Solver* aLinSolver )
        : Nonlinear_Algorithm()
{
    mLinSolverManager = aLinSolver;
}

//--------------------------------------------------------------------------------------------------------------------------

Newton_Solver::~Newton_Solver()
{
    if ( mLinSolverOwned )
    {
        delete mLinSolverManager;
    }
}

//--------------------------------------------------------------------------------------------------------------------------

void Newton_Solver::solver_nonlinear_system( Nonlinear_Problem* aNonlinearProblem )
{
    mMyNonLinSolverManager->set_converged( false );

    Tracer tTracer( "NonLinearAlgorithm", "Newton", "Solve" );

    // set nonlinear system
    mNonlinearProblem = aNonlinearProblem;

    const sint tConfiguredMaxIts = mParameterListNonlinearSolver.get< sint >( "NLA_max_iter" );
    sint       tMaxIts           = tConfiguredMaxIts;

    // get time offset for output
    real tTimeOffSet = mParameterListNonlinearSolver.get< real >( "NLA_time_offset" );

    // increase maximum number of iterations by one if static residual is required
    if ( mMyNonLinSolverManager->get_compute_static_residual_flag() )
    {
        tMaxIts++;
    }

    // get iteration id when references norm are computed
    sint tRefIts = mParameterListNonlinearSolver.get< sint >( "NLA_ref_iter" );

    // get option for computing residual and jacobian: separate or together
    bool tCombinedResJacAssembly = mParameterListNonlinearSolver.get< bool >( "NLA_combined_res_jac_assembly" );

    // set relaxation strategy
    Solver_Relaxation tRelaxationStrategy( mParameterListNonlinearSolver );

    // set solver load control strategy
    Solver_Load_Control tLoadControlStrategy( mParameterListNonlinearSolver );

    Solver_Nonconformal_Remapping tRemappingStrategy( mParameterListNonlinearSolver );

    // initialize flags
    bool tRebuildJacobian = true;

    // Load continuation belongs to the forward solve. The adjoint uses the
    // linearization of the completed forward state without another load ramp.
    const bool tIsForwardAnalysis = mMyNonLinSolverManager->get_solver_interface()->is_forward_analysis();
    real       tLoadFactor        = tIsForwardAnalysis ? tLoadControlStrategy.get_initial_load_factor() : 1.0;

    const bool tFixedLoad = mParameterListNonlinearSolver.get< sol::SolverLoadControlType >( "NLA_load_control_strategy" )
                         == sol::SolverLoadControlType::Constant;
    const real tTargetLoad = tFixedLoad ? tLoadFactor : 1.0;

    // initialize convergence monitoring
    Convergence tConvergence( tRefIts );

    real tRelaxationParameter = 0.0;
    real tOutputTime          = 0.0;

    // Newton loop
    for ( sint It = 1; It <= tMaxIts; ++It )
    {
        // log solver iteration
        MORIS_LOG_ITERATION();

        // output pseudo time step
        if ( mMyNonLinSolverManager->get_solver_interface()->is_forward_analysis() && tTimeOffSet > 0.0 )
        {
            // increment pseudo time for output
            tOutputTime += tTimeOffSet;

            // write current solution to output 0
            mMyNonLinSolverManager->get_solver_interface()->initiate_output( 0, tOutputTime, false );
        }

        // assemble RHS and Jac
        if ( It > 1 )
        {
            tRebuildJacobian = mParameterListNonlinearSolver.get< bool >( "NLA_rebuild_jacobian" );
        }

        // pause if needed
        if ( mMyNonLinSolverManager->get_solver_interface()->is_forward_analysis() )
        {
            mForwardPauseFunction();
        }
        else
        {
            mSensitivityPauseFunction();

            // For sensitivity analysis only: set current solution to LHS of linear system as residual is defined by A x - b
            mNonlinearProblem->get_linearized_problem()->set_free_solver_LHS( mNonlinearProblem->get_full_vector() );
        }

        // print and store relative residual in logger
        MORIS_LOG_SPEC( "LoadFactor", tLoadFactor );

        gLogger.set_action_data(
                "NonLinearAlgorithm",
                "Newton",
                "Solve",
                "LoadFactor",
                tLoadFactor );

        if ( !mMyNonLinSolverManager->get_solver_interface()->is_forward_analysis() )
        {
            if ( It == 1 )
            {
                mNonlinearProblem->update_fem_model();
            }
        }
        else
        {
            if ( tRemappingStrategy.requires_remapping( It, mMyNonLinSolverManager, tLoadFactor ) )
            {
                mNonlinearProblem->update_fem_model();
            }
        }

        // build residual and jacobian
        // restart and switch not clear
        if ( It == 1 && mParameterListNonlinearSolver.get< sint >( "NLA_restart" ) != 0 )
        {
            sint tRestart = mParameterListNonlinearSolver.get< sint >( "NLA_restart" );

            mNonlinearProblem->build_linearized_problem( tRebuildJacobian, It, tRestart );
        }
        else
        {
            mNonlinearProblem->build_linearized_problem( tRebuildJacobian, tCombinedResJacAssembly, It );
        }

        // check for convergence
        bool tHardBreak = false;

        bool tIsConverged = tConvergence.check_for_convergence(
                this,
                It,
                tMaxIts,
                tHardBreak );

        // exit if convergence criterion is met
        if ( tIsConverged and tLoadFactor >= tTargetLoad )
        {
            mMyNonLinSolverManager->set_converged( true );
            MORIS_LOG_INFO( "Number of Iterations (Convergence): %d", It );
            break;
        }

        // check if hard break is triggered or maximum iterations are reached
        if ( tHardBreak or ( It == tMaxIts && tMaxIts > 1 ) )
        {
            MORIS_LOG_INFO( "Number of Iterations (Hard Stop): %d", It );
            if ( tHardBreak )
            {
                mMyNonLinSolverManager->set_solve_failed();
            }
            else if ( tConfiguredMaxIts > 1 && It > tRefIts && tLoadFactor >= tTargetLoad )
            {
                mMyNonLinSolverManager->set_iteration_limit();
            }
            break;
        }

        // Determine if new search direction needs to be computed and compute relaxation value
        bool tComputeSearchDirection = tRelaxationStrategy.eval(
                It,
                mMyNonLinSolverManager,
                tRelaxationParameter );

        // Check that constant relaxation strategy with relaxation equals 1 is used in case of sensitivity analysis
        if ( !mMyNonLinSolverManager->get_solver_interface()->is_forward_analysis() )
        {
            MORIS_ERROR( tComputeSearchDirection && std::abs( tRelaxationParameter - 1.0 ) < 1e-12,
                    "Newton_Solver::solver_nonlinear_system - Incorrect relaxation strategy used for sensitivity analysis.\n" );
        }

        // Load control may schedule a different load after the linear solve.
        const bool tAssembledAtTargetLoad = tLoadFactor >= tTargetLoad;

        // Solve linear system to compute new search direction
        if ( tComputeSearchDirection )
        {
            // For forward analysis only: Use current solution as initial guess of linear solver
            if ( mMyNonLinSolverManager->get_solver_interface()->is_forward_analysis() )
            {
                mNonlinearProblem->get_linearized_problem()->set_free_solver_LHS( mNonlinearProblem->get_full_vector() );
            }

            // Solve linear system
            this->solve_linear_system( It, tHardBreak );

            // A failed linear solve cannot supply a valid Newton update.
            if ( tHardBreak )
            {
                mMyNonLinSolverManager->set_solve_failed();
                break;
            }

            if ( tIsForwardAnalysis )
            {
                tLoadControlStrategy.eval(
                        It,
                        mMyNonLinSolverManager,
                        tLoadFactor );
            }
        }

        // if it is an eigen problem do not update the solution
        if ( mParameterListNonlinearSolver.get< bool >( "NLA_is_eigen_problem" ) )
        {
            mMyNonLinSolverManager->set_solve_completed();
            return;
        }
        // Update solution
        ( mNonlinearProblem->get_full_vector() )->vec_plus_vec(    //
                -tRelaxationParameter,
                *mNonlinearProblem->get_linearized_problem()->get_full_solver_LHS(),
                1.0 );

        // A configured single correction can complete before a diagnostic residual pass.
        if ( tConfiguredMaxIts == 1 && tComputeSearchDirection && tAssembledAtTargetLoad )
        {
            mMyNonLinSolverManager->set_solve_completed();
        }
    }
}

//--------------------------------------------------------------------------------------------------------------------------

void Newton_Solver::solve_linear_system(
        sint& aIter,
        bool& aHardBreak )
{
    if ( !( mMyNonLinSolverManager->get_solver_interface()->is_forward_analysis() ) )
    {
        // Solve linear system
        mLinSolverManagerForAdjoint->solver_linear_system( mNonlinearProblem->get_linearized_problem(), aIter );
        aHardBreak = mLinSolverManagerForAdjoint->get_last_solve_status() != 0;
    }
    else
    {
        // Solve linear system
        mLinSolverManager->solver_linear_system( mNonlinearProblem->get_linearized_problem(), aIter );
        aHardBreak = mLinSolverManager->get_last_solve_status() != 0;

        // The next Newton iteration measures the true residual and can correct an inaccurate update. This does not
        // hold for a single correction or an eigen problem, nor for the adjoint solve above.
        const bool tResidualIsRechecked =
                mParameterListNonlinearSolver.get< sint >( "NLA_max_iter" ) > 1
                && !mParameterListNonlinearSolver.get< bool >( "NLA_is_eigen_problem" );

        if ( aHardBreak
                && tResidualIsRechecked
                && mLinSolverManager->reached_iteration_limit()
                && !mLinSolverManager->stops_at_iteration_limit() )
        {
            MORIS_LOG_WARNING( "Linear solver reached its iteration limit in Newton iteration %d; continuing with the inaccurate update.", aIter );
            aHardBreak = false;
        }
    }
}

//--------------------------------------------------------------------------------------------------------------------------

void Newton_Solver::get_full_solution( Matrix< DDRMat >& LHSValues )
{
    mNonlinearProblem->get_full_vector()->extract_copy( LHSValues );
}

//--------------------------------------------------------------------------------------------------------------------------

void Newton_Solver::get_solution( Matrix< DDRMat >& LHSValues )
{
    mNonlinearProblem->get_full_vector()->extract_copy( LHSValues );
}

//--------------------------------------------------------------------------------------------------------------------------

void Newton_Solver::extract_my_values(
        const uint&                 aNumIndices,
        const Matrix< DDSMat >&     aGlobalBlockRows,
        const uint&                 aBlockRowOffsets,
        Vector< Matrix< DDRMat > >& LHSValues )
{
    mNonlinearProblem->get_full_vector()->extract_my_values( aNumIndices, aGlobalBlockRows, aBlockRowOffsets, LHSValues );
}

//--------------------------------------------------------------------------------------------------------------------------
