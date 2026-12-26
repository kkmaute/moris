/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_NLA_Convergence.cpp
 *
 */
#include <ctime>

#include "cl_SOL_Enums.hpp"

#include "cl_SOL_Dist_Vector.hpp"
#include "cl_NLA_Convergence.hpp"

#include "cl_DLA_Linear_Problem.hpp"

#include "cl_Communication_Tools.hpp"

#include "cl_Logger.hpp"
#include "cl_Tracer.hpp"

namespace moris::NLA
{
    //--------------------------------------------------------------------------------------------------------------------------
    bool
    Convergence::check_for_convergence(
            Nonlinear_Algorithm* tNonLinSolver,
            moris::sint          aIt,
            moris::sint          aMaxIter,
            bool&                aHartBreak )
    {
        // initialize return value
        bool tIsConverged = false;

        // compute norm of solution(s)
        Vector< moris::real > solNorm = tNonLinSolver->mNonlinearProblem->get_linearized_problem()->get_free_solver_LHS()->vec_norm2();

        // compute residual norm which is the norm of the RHS of the linearized problem
        real tResNorm = tNonLinSolver->mNonlinearProblem->get_linearized_problem()->get_solver_RHS()->vec_norm2()( 0 );

        // An equilibrated starting load has no relative residual scale. Use
        // the first nonzero residual once load continuation creates an imbalance.
        const bool tInitializeReference = aIt <= mRefIterationID;
        real       tRefNorm             = tInitializeReference ? 0.0 : tNonLinSolver->mMyNonLinSolverManager->get_ref_norm();
        if ( tInitializeReference || ( tRefNorm == 0.0 && tResNorm > 0.0 ) )
        {
            // set reference norm
            tRefNorm      = tResNorm;
            mPreviousNorm = tRefNorm;

            // store reference with solver manager of solver algorithm
            tNonLinSolver->mMyNonLinSolverManager->set_ref_norm( tRefNorm );

            // compute static residual norm
            if ( tNonLinSolver->mMyNonLinSolverManager->get_compute_static_residual_flag() )
            {
                // compute and store static residual
                real tStaticResNorm = tNonLinSolver->mNonlinearProblem->get_static_residual_norm();

                // store reference with solver manager of solver algorithm
                if ( tInitializeReference || tNonLinSolver->mMyNonLinSolverManager->get_static_ref_norm() == 0.0 )
                {
                    tNonLinSolver->mMyNonLinSolverManager->set_static_ref_norm( tStaticResNorm );
                    MORIS_LOG_SPEC( "StaticReferenceNorm", tStaticResNorm );
                }
            }

            // log reference norm
            MORIS_LOG_SPEC( "ReferenceNorm", tRefNorm );
        }

        // log residual and solution norms
        MORIS_LOG_SPEC( "ResidualNorm", tResNorm );
        MORIS_LOG_SPEC( "SolutionNorm", solNorm( 0 ) );

        // store current residual with solver manager of solver algorithm
        tNonLinSolver->mMyNonLinSolverManager->set_residual_norm( tResNorm );

        // log relative drop of residual
        if ( aIt > mRefIterationID && tRefNorm > 0.0 )
        {
            MORIS_LOG_SPEC( "RelResidualDrop", tResNorm / tRefNorm );
            MORIS_LOG_SPEC( "RelResidualChange", ( tResNorm - mPreviousNorm ) / tRefNorm );
            mPreviousNorm = tResNorm;
        }

        // check that residual is valid
        MORIS_ERROR( !( std::isnan( tResNorm ) || std::isinf( tResNorm ) ),
                "Convergence::check_for_convergence(): Residual contains NAN or INF, exiting!" );

        // check that residual does not exceed upper limit (should defined in MORIS global definitions)
        MORIS_ERROR( !( tResNorm > 1e20 ),
                "Convergence::check_for_convergence(): Residual Norm has exceeded 1e20" );

        // Check for convergence
        if ( ( aIt > mRefIterationID ) && ( tResNorm < tRefNorm * tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_rel_res_norm_drop" ) ) )
        {
            MORIS_LOG_INFO( "NlinResDrop < %6.1e", tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_rel_res_norm_drop" ) );

            tIsConverged = true;
        }
        else if ( ( aIt > mRefIterationID ) && ( tResNorm < tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_tot_res_norm" ) ) )
        {
            MORIS_LOG_INFO( "NlinResDrop < %6.1e", tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_rel_res_norm_drop" ) );

            tIsConverged = true;
        }
        else if ( ( aIt > mRefIterationID ) && ( tResNorm > tRefNorm * tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_max_rel_res_norm" ) ) )
        {
            MORIS_LOG_INFO( "MaxRelResNorm > %6.1e", tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_max_rel_res_norm" ) );

            tIsConverged = false;

            if ( tNonLinSolver->mParameterListNonlinearSolver.get< bool >( "NLA_hard_break" ) )
            {
                aHartBreak = true;
            }
        }

        // Store data at final iteration; skip if aMaxIter equals mRefIterationID
        if ( tIsConverged or aHartBreak or ( aIt == aMaxIter && aMaxIter > mRefIterationID ) )
        {
            // store relative number of iterations
            tNonLinSolver->mMyNonLinSolverManager->set_relative_number_iterations( ( (real)aIt ) / aMaxIter );

            // compute static residual norm
            if ( tNonLinSolver->mMyNonLinSolverManager->get_compute_static_residual_flag() )
            {
                // compute and store static residual
                real tStaticResNorm = tNonLinSolver->mNonlinearProblem->get_static_residual_norm();

                // store reference with solver manager of solver algorithm
                tNonLinSolver->mMyNonLinSolverManager->set_static_residual_norm( tStaticResNorm );

                // log norm pf static residual
                MORIS_LOG_SPEC( "StaticResidualNorm", tStaticResNorm );
            }
        }

        return tIsConverged;
    }

    //--------------------------------------------------------------------------------------------------------------------------

    bool
    Convergence::check_for_convergence(
            Nonlinear_Algorithm* tNonLinSolver,
            moris::sint          aIt,
            bool&                aHartBreak )
    {
        // initialize return value
        bool tIsConverged = false;

        // get current and reference residual norms
        real tResNorm = tNonLinSolver->mMyNonLinSolverManager->get_residual_norm();
        real tRefNorm = tNonLinSolver->mMyNonLinSolverManager->get_ref_norm();

        // A block sweep can first develop a nonzero residual after the
        // initial load increase, just as a monolithic Newton solve can.
        if ( tRefNorm == 0.0 && tResNorm > 0.0 )
        {
            tRefNorm = tResNorm;
            tNonLinSolver->mMyNonLinSolverManager->set_ref_norm( tRefNorm );
        }

        // log reference norm
        if ( aIt <= mRefIterationID )
        {
            MORIS_LOG_SPEC( "ReferenceNorm", tRefNorm );

            // log static reference residual norm
            if ( tNonLinSolver->mMyNonLinSolverManager->get_compute_static_residual_flag() )
            {
                const real tStaticRefNorm = tNonLinSolver->mMyNonLinSolverManager->get_static_ref_norm();

                MORIS_LOG_SPEC( "StaticReferenceNorm", tStaticRefNorm );
            }
        }

        // log residual and solution norms
        MORIS_LOG_SPEC( "ResidualNorm", tResNorm );

        // log relative drop of residual
        if ( aIt > mRefIterationID )
        {
            MORIS_LOG_SPEC( "RelResidualDrop", tResNorm / ( tRefNorm + MORIS_REAL_EPS ) );
        }

        // check that residual is valid
        MORIS_ERROR( !( std::isnan( tResNorm ) || std::isinf( tResNorm ) ),
                "Convergence::check_for_convergence(): Residual contains NAN or INF, exiting!" );

        // check that residual does not exceed upper limit (should defined in MORIS global definitions)
        MORIS_ERROR( !( tResNorm > 1e20 ),
                "Convergence::check_for_convergence(): Residual Norm has exceeded 1e20" );

        // log static residual norm and relative drop in static residual
        if ( tNonLinSolver->mMyNonLinSolverManager->get_compute_static_residual_flag() )
        {
            real       tStaticRefNorm = tNonLinSolver->mMyNonLinSolverManager->get_static_ref_norm();
            const real tStaticResNorm = tNonLinSolver->mMyNonLinSolverManager->get_static_residual_norm();
            if ( tStaticRefNorm == 0.0 && tStaticResNorm > 0.0 )
            {
                tStaticRefNorm = tStaticResNorm;
                tNonLinSolver->mMyNonLinSolverManager->set_static_ref_norm( tStaticRefNorm );
            }

            MORIS_LOG_SPEC( "StaticResidualNorm", tStaticResNorm );

            if ( aIt > mRefIterationID )
            {
                MORIS_LOG_SPEC( "StaticResDrop", tStaticResNorm / ( tStaticRefNorm + MORIS_REAL_EPS ) );
            }
        }

        // Check for convergence
        if ( ( aIt >= mRefIterationID ) && ( tResNorm < tRefNorm * tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_rel_res_norm_drop" ) ) )
        {
            MORIS_LOG_INFO( "NlinResDrop < %6.1e", tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_rel_res_norm_drop" ) );

            tIsConverged = true;
        }
        else if ( ( aIt >= mRefIterationID ) && ( tResNorm < tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_tot_res_norm" ) ) )
        {
            MORIS_LOG_INFO( "NlinResNorm < %6.1e", tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_tot_res_norm" ) );

            tIsConverged = true;
        }
        else if ( ( aIt >= mRefIterationID )
                  && ( tResNorm > tRefNorm * tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_max_rel_res_norm" ) ) )
        {
            MORIS_LOG_INFO( "MaxRelResNorm > %6.1e", tNonLinSolver->mParameterListNonlinearSolver.get< moris::real >( "NLA_max_rel_res_norm" ) );

            tIsConverged = false;

            if ( tNonLinSolver->mParameterListNonlinearSolver.get< bool >( "NLA_hard_break" ) )
            {
                aHartBreak = true;
            }
        }

        return tIsConverged;
    }
}    // namespace moris::NLA
