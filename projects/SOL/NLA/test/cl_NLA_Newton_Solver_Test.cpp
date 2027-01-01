/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_NLA_Newton_Solver_Test.cpp
 *
 */

#include "catch.hpp"
#include <memory>
#include "fn_equal_to.hpp"
#include "fn_norm.hpp"
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"

#include "cl_DLA_Solver_Factory.hpp"
#include "cl_DLA_Linear_Solver_Aztec.hpp"
#include "cl_DLA_Linear_Solver.hpp"
#include "cl_DLA_Linear_Problem.hpp"
#include "cl_DLA_Linear_Solver_Algorithm.hpp"
#include "cl_SOL_Warehouse.hpp"
#include "cl_NLA_NLBGS.hpp"
#include "cl_SOL_Dist_Vector.hpp"
#include "cl_SOL_Matrix_Vector_Factory.hpp"
#include "cl_NLA_Solver_Load_Control.hpp"

#include "fn_PRM_SOL_Parameters.hpp"

#define protected public
#define private public
#include "cl_NLA_Nonlinear_Solver.hpp"
#include "cl_NLA_Nonlinear_Solver_Factory.hpp"
#include "cl_NLA_Newton_Solver.hpp"
#include "cl_NLA_Nonlinear_Problem.hpp"
#include "cl_NLA_Solver_Interface_Proxy.hpp"
#undef protected
#undef private

namespace moris
{
    Matrix< DDRMat >
    test_residual1(
            const moris::sint       aNX,
            const moris::sint       aNY,
            const moris::real       aLambda,
            const Matrix< DDRMat >& tMyValues,
            const moris::uint       aEquationObjectInd )
    {
        Matrix< DDRMat > tResidual( 2, 1, 0.0 );
        tResidual( 0, 0 ) = ( 0.4 - 10 * tMyValues( 0, 0 ) - 0.4 * std::pow( tMyValues( 1, 0 ), 3 ) + 5 * std::pow( tMyValues( 1, 0 ), 2 ) );
        tResidual( 1, 0 ) = ( 0.15 - 0.4 * std::pow( tMyValues( 0, 0 ), 3 ) + 3 * std::pow( tMyValues( 0, 0 ), 2 ) - 10 * tMyValues( 1, 0 ) );

        return tResidual;
    }

    Matrix< DDRMat >
    test_jacobian1(
            const moris::sint       aNX,
            const moris::sint       aNY,
            const Matrix< DDRMat >& tMyValues,
            const moris::uint       aEquationObjectInd )
    {
        Matrix< DDRMat > tJacobian( 2, 2, 0.0 );

        tJacobian( 0, 0 ) = -10;
        tJacobian( 0, 1 ) = -1.2 * std::pow( tMyValues( 0, 0 ), 2 ) + 6 * tMyValues( 0, 0 );
        tJacobian( 1, 0 ) = -1.2 * std::pow( tMyValues( 1, 0 ), 2 ) + 10 * tMyValues( 1, 0 );
        tJacobian( 1, 1 ) = -10;

        return tJacobian;
    }

    Matrix< DDSMat >
    test_topo1(
            const moris::sint aNX,
            const moris::sint aNY,
            const moris::uint aEquationObjectInd )
    {
        moris::Matrix< moris::DDSMat > tTopo( 2, 1, -1 );

        for ( moris::sint Ik = 0; Ik < 2; Ik++ )
        {
            tTopo( Ik, 0 ) = Ik;
        }

        return tTopo;
    }

    Matrix< DDRMat >
    test_residual_bratu(
            const moris::sint       aNX,
            const moris::sint       aNY,
            const moris::real       aLambda,
            const Matrix< DDRMat >& tMyValues,
            const moris::uint       aEquationObjectInd )
    {
        moris::sint tEquationObjectOffset = par_rank() * ( aNX * aNX / par_size() );

        moris::sint j      = std::floor( ( aEquationObjectInd + tEquationObjectOffset ) / aNX );
        moris::sint i      = ( aEquationObjectInd + tEquationObjectOffset ) - ( j * aNX );
        moris::real lambda = 2;
        moris::sint tN     = aNX;

        Matrix< DDRMat > tF( 1, 1, 0.0 );

        moris::real hx    = 1.0 / ( tN - 1 );
        moris::real hy    = 1.0 / ( tN - 1 );
        moris::real sc    = hx * hy * lambda;
        moris::real hxdhy = hx / hy;
        moris::real hydhx = hy / hx;

        if ( i == 0 || j == 0 || i == tN - 1 || j == tN - 1 )
        {
            tF( 0, 0 ) = tMyValues( ( j * tN ) + i, 0 );
        }
        else
        {
            moris::real u   = tMyValues( ( j * tN ) + i, 0 );
            moris::real uxx = ( 2.0 * u - tMyValues( ( j * tN ) + i - 1, 0 ) - tMyValues( ( j * tN ) + i + 1, 0 ) ) * hydhx;
            moris::real uyy = ( 2.0 * u - tMyValues( ( ( j - 1 ) * tN ) + i, 0 ) - tMyValues( ( ( j + 1 ) * tN ) + i, 0 ) ) * hxdhy;
            tF( 0, 0 )      = uxx + uyy - sc * std::exp( u );
        }

        Matrix< DDRMat > tResidual( 5, 1, 0.0 );

        tResidual( 2, 0 ) = tF( 0, 0 );

        return tResidual;
    }

    Matrix< DDRMat >
    test_jacobian_bratu(
            const moris::sint       aNX,
            const moris::sint       aNY,
            const Matrix< DDRMat >& tMyValues,
            const moris::uint       aEquationObjectInd )
    {
        moris::sint tEquationObjectOffset = par_rank() * ( aNX * aNX / par_size() );

        moris::sint j      = std::floor( ( aEquationObjectInd + tEquationObjectOffset ) / aNX );
        moris::sint i      = ( aEquationObjectInd + tEquationObjectOffset ) - ( j * aNX );
        moris::real lambda = 2;
        moris::sint tN     = aNX;

        Matrix< DDRMat > tVal( 1, 5, 0.0 );

        moris::real hx    = 1.0 / ( tN - 1 );
        moris::real hy    = 1.0 / ( tN - 1 );
        moris::real sc    = hx * hy * lambda;
        moris::real hxdhy = hx / hy;
        moris::real hydhx = hy / hx;

        if ( i == 0 || j == 0 || i == tN - 1 || j == tN - 1 )
        {
            tVal( 0, 0 ) = 0.0;
            tVal( 0, 1 ) = 0.0;
            tVal( 0, 2 ) = 1.0;
            tVal( 0, 3 ) = 0.0;
            tVal( 0, 4 ) = 0.0;
        }
        else
        {
            moris::real u = tMyValues( ( j * tN ) + i, 0 );

            tVal( 0, 0 ) = -hxdhy;
            tVal( 0, 1 ) = -hydhx;
            tVal( 0, 2 ) = 2.0 * ( hxdhy + hydhx ) - sc * std::exp( u );
            tVal( 0, 3 ) = -hydhx;
            tVal( 0, 4 ) = -hxdhy;
        }

        moris::Matrix< moris::DDRMat > tJacobian( 5, 5, 0.0 );

        for ( moris::sint Ik = 0; Ik < 5; Ik++ )
        {
            tJacobian( 2, Ik ) = tVal( 0, Ik );
        }

        return tJacobian;
    }

    Matrix< DDSMat >
    test_topo_bratu(
            const moris::sint aNX,
            const moris::sint aNY,
            const moris::uint aEquationObjectInd )
    {

        moris::sint tEquationObjectOffset = par_rank() * ( aNX * aNX / par_size() );

        moris::sint j  = std::floor( ( aEquationObjectInd + tEquationObjectOffset ) / aNX );
        moris::sint i  = ( aEquationObjectInd + tEquationObjectOffset ) - ( j * aNX );
        moris::sint tN = aNX;

        Matrix< DDSMat > tCol( 1, 5, 0 );

        tCol( 0, 0 ) = ( ( ( j - 1 ) * tN ) + i );
        tCol( 0, 1 ) = ( ( j * tN ) + i - 1 );
        tCol( 0, 2 ) = ( ( j * tN ) + i );
        tCol( 0, 3 ) = ( ( j * tN ) + i + 1 );
        tCol( 0, 4 ) = ( ( ( j + 1 ) * tN ) + i );

        moris::Matrix< moris::DDSMat > tTopo( 5, 1, -1 );

        for ( moris::sint Ik = 0; Ik < 5; Ik++ )
        {
            if ( tCol( 0, Ik ) < 0 )
            {
                tCol( 0, Ik ) = ( tN * tN );
            }
            else if ( tCol( 0, Ik ) > ( tN * tN ) - 1 )
            {
                tCol( 0, Ik ) = ( tN * tN );
            }
            tTopo( Ik, 0 ) = tCol( 0, Ik );
        }

        return tTopo;
    }

    //------------------------------------------------------------------------------

    namespace NLA
    {
        namespace
        {
            uint gJacobianCalls = 0;

            Matrix< DDRMat >
            zero_residual( sint, sint, real, const Matrix< DDRMat >&, uint )
            {
                return Matrix< DDRMat >( 2, 1, 0.0 );
            }

            Matrix< DDRMat >
            ramp_residual( sint, sint, real, const Matrix< DDRMat >& aValues, uint )
            {
                const real tLoad = gLogger.get_action_data( "NonLinearAlgorithm", "Newton", "Solve", "LoadFactor" );
                const real tX    = aValues( 0 );
                return { { tLoad - tX - tX * tX }, { -aValues( 1 ) } };
            }

            Matrix< DDRMat >
            ramp_jacobian( sint, sint, const Matrix< DDRMat >& aValues, uint )
            {
                return { { -1.0 - 2.0 * aValues( 0 ), 0.0 }, { 0.0, -1.0 } };
            }

            class Adjoint_Input : public NLA_Solver_Interface_Proxy
            {
              public:
                sol::Dist_Vector* mCarry = nullptr;

                Adjoint_Input()
                        : NLA_Solver_Interface_Proxy( 2, 1, 1, 1, zero_residual, test_jacobian1, test_topo1 )
                {
                }

                sol::Dist_Vector* get_adjoint_time_coupling() override
                {
                    return mCarry;
                }
            };

            Matrix< DDRMat >
            counted_jacobian( sint aNX, sint aNY, const Matrix< DDRMat >& aValues, uint aElement )
            {
                ++gJacobianCalls;
                return test_jacobian1( aNX, aNY, aValues, aElement );
            }

            class Status_Newton : public Newton_Solver
            {
                bool mSucceeds;

              public:
                uint mCalls          = 0;
                bool mHardFailure    = false;
                bool mCompleteUpdate = false;
                bool mFailRankZero   = false;

                explicit Status_Newton( bool aSucceeds )
                        : Newton_Solver( prm::create_nonlinear_algorithm_parameter_list() )
                        , mSucceeds( aSucceeds )
                {
                }

                void solver_nonlinear_system( Nonlinear_Problem* ) override
                {
                    ++mCalls;
                    mMyNonLinSolverManager->set_converged( mSucceeds );
                    if ( mHardFailure || ( mFailRankZero && par_rank() == 0 ) )
                    {
                        mMyNonLinSolverManager->set_solve_failed();
                    }
                    else if ( mCompleteUpdate )
                    {
                        mMyNonLinSolverManager->set_solve_completed();
                    }
                }
            };

            class Production_Input : public NLA_Solver_Interface_Proxy
            {
              public:
                using NLA_Solver_Interface_Proxy::get_my_local_global_overlapping_map;

                Production_Input()
                        : NLA_Solver_Interface_Proxy( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 )
                {
                }

                Matrix< DDSMat > get_my_local_global_overlapping_map( const Vector< MSI::Dof_Type >& ) override
                {
                    return NLA_Solver_Interface_Proxy::get_my_local_global_overlapping_map();
                }
            };

            class Pseudo_Time_Input : public Production_Input
            {
                sol::Dist_Vector* mPreviousSolution = nullptr;
                Matrix< DDRMat >  mPreviousFrame    = { { 0.0 }, { 1.0 } };

              public:
                Matrix< DDRMat > get_time() override
                {
                    return { { 1.0 }, { 2.0 } };
                }

                Matrix< DDRMat > get_previous_time() override
                {
                    return mPreviousFrame;
                }

                void set_previous_time( const Matrix< DDRMat >& aTime ) override
                {
                    mPreviousFrame = aTime;
                }

                sol::Dist_Vector* get_solution_vector_prev_time_step() override
                {
                    return mPreviousSolution;
                }

                void set_solution_vector_prev_time_step( sol::Dist_Vector* aVector ) override
                {
                    mPreviousSolution = aVector;
                }
            };

            class Pseudo_Time_Block : public Newton_Solver
            {
              public:
                Vector< real > mSteps;

                Pseudo_Time_Block()
                        : Newton_Solver( prm::create_nonlinear_algorithm_parameter_list() )
                {
                }

                void solver_nonlinear_system( Nonlinear_Problem* ) override
                {
                    mSteps.push_back( gLogger.get_action_data( "NonLinearAlgorithm", "NLBGS", "Solve", "PseudoTimeStep" ) );
                    const uint tSweep = mSteps.size();
                    const real tNorm  = tSweep == 1 ? 1.0 : ( tSweep == 2 ? 0.5 : 0.0 );
                    mMyNonLinSolverManager->set_ref_norm( 1.0 );
                    mMyNonLinSolverManager->set_static_ref_norm( 1.0 );
                    mMyNonLinSolverManager->set_residual_norm( tNorm );
                    mMyNonLinSolverManager->set_static_residual_norm( tNorm );
                    mMyNonLinSolverManager->set_relative_number_iterations( tSweep == 2 ? 1.0 : 0.5 );

                    if ( tSweep == 2 )
                    {
                        mMyNonLinSolverManager->set_iteration_limit();
                    }
                    else
                    {
                        mMyNonLinSolverManager->set_converged( true );
                    }
                }
            };

            class Failed_Linear_Algorithm : public dla::Linear_Solver_Algorithm
            {
              public:
                Failed_Linear_Algorithm()
                        : Linear_Solver_Algorithm( prm::create_linear_algorithm_parameter_list_amesos() )
                {
                }

                sint solve_linear_system() override
                {
                    return 1;
                }

                sint solve_linear_system( dla::Linear_Problem*, sint ) override
                {
                    return 1;
                }
            };

            // Solves the system, returns only part of the correction and reports a failure,
            // like an iterative solver that stops early.
            class Limited_Linear_Algorithm : public dla::Linear_Solver_Algorithm
            {
                std::shared_ptr< dla::Linear_Solver_Algorithm > mSolver;

              public:
                explicit Limited_Linear_Algorithm( bool aReachesLimit )
                        : Linear_Solver_Algorithm( prm::create_linear_algorithm_parameter_list_amesos() )
                        , mSolver( dla::Solver_Factory().create_solver( prm::create_linear_algorithm_parameter_list_amesos() ) )
                {
                    mReachedIterationLimit = aReachesLimit;
                }

                sint solve_linear_system() override
                {
                    return 1;
                }

                sint solve_linear_system( dla::Linear_Problem* aProblem, sint aIter ) override
                {
                    REQUIRE( mSolver->solve_linear_system( aProblem, aIter ) == 0 );
                    aProblem->get_free_solver_LHS()->scale_vector( 0.9 );
                    return 1;
                }
            };
        }    // namespace

        // Use the serial two-DOF proxy to verify that combined assembly refreshes
        // the residual while preserving a frozen Jacobian until explicitly rebuilt.
        TEST_CASE( "NLA combined assembly respects frozen Jacobian", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            NLA_Solver_Interface_Proxy tInput( 2, 1, 1, 1, test_residual1, counted_jacobian, test_topo1 );
            Nonlinear_Problem          tProblem( &tInput, 0, true, sol::MapType::Epetra );
            tInput.set_solution_vector( tProblem.get_full_vector() );
            gJacobianCalls = 0;
            tProblem.build_linearized_problem( true, true, 1 );
            const uint tInitialCalls = gJacobianCalls;
            REQUIRE( tInitialCalls > 0 );

            tProblem.get_full_vector()->vec_put_scalar( 0.2 );
            tInput.set_solution_vector( tProblem.get_full_vector() );
            tProblem.build_linearized_problem( false, true, 2 );
            CHECK( gJacobianCalls == tInitialCalls );
            Matrix< DDRMat > tResidual;
            tProblem.get_linearized_problem()->get_solver_RHS()->extract_copy( tResidual );
            REQUIRE( tResidual.numel() == 2 );
            CHECK( tResidual( 0 ) == Approx( -1.4032 ) );
            CHECK( tResidual( 1 ) == Approx( -1.7332 ) );

            tProblem.build_linearized_problem( true, true, 3 );
            CHECK( gJacobianCalls == 2 * tInitialCalls );
        }

        // The modified-Newton solve must reach the same stored two-DOF solution
        // while computing its Jacobian only once with combined assembly enabled.
        TEST_CASE( "NLA frozen Jacobian converges to the stored solution", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            NLA_Solver_Interface_Proxy tInput( 2, 1, 1, 1, test_residual1, counted_jacobian, test_topo1 );
            Nonlinear_Problem          tProblem( &tInput, 0, true, sol::MapType::Epetra );
            dla::Linear_Solver         tLinearSolver;
            Nonlinear_Solver           tManager;
            tManager.set_solver_interface( &tInput );
            dla::Solver_Factory tLinearFactory;
            auto                tLinearParameters = prm::create_linear_algorithm_parameter_list_amesos();
            tLinearSolver.set_linear_algorithm( tLinearFactory.create_solver( tLinearParameters ) );

            auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
            tParameters.set( "NLA_rebuild_jacobian", false );
            tParameters.set( "NLA_combined_res_jac_assembly", true );
            tParameters.set( "NLA_max_iter", 20 );
            tParameters.set( "NLA_rel_res_norm_drop", 1e-12 );
            tParameters.set( "NLA_tot_res_norm", 1e-12 );
            auto tNewton = std::make_shared< Newton_Solver >( tParameters );
            tNewton->set_linear_solver( &tLinearSolver );
            tManager.set_nonlinear_algorithm( tNewton, 0 );
            gJacobianCalls = 0;
            tManager.solve( &tProblem );

            REQUIRE( tManager.has_converged() );
            CHECK( gJacobianCalls == 1 );
            Matrix< DDRMat > tSolution;
            tProblem.get_full_vector()->extract_copy( tSolution );
            // References are the established values in Newton Solver Test Amesos.
            CHECK( tSolution( 0 ) == Approx( 0.04011965 ).margin( 1e-7 ) );
            CHECK( tSolution( 1 ) == Approx( 0.0154803 ).margin( 1e-7 ) );
            CHECK( tProblem.get_linearized_problem()->get_solver_RHS()->vec_norm2()( 0 ) < 1e-11 );
        }

        // Failed algorithms must enter the configured fallback, with its manager
        // attached, and stop safely when the configured list is exhausted.
        TEST_CASE( "NLA fallback follows convergence status", "[NLASolverRegression]" )
        {
            auto tParameters = prm::create_nonlinear_solver_parameter_list();
            tParameters.set( "NLA_max_non_lin_solver_restarts", 1 );
            Nonlinear_Solver tSolver( tParameters );
            auto             tPrimary  = std::make_shared< Status_Newton >( false );
            auto             tFallback = std::make_shared< Status_Newton >( true );
            tSolver.set_nonlinear_algorithm( tPrimary, 0 );
            tSolver.set_nonlinear_algorithm( tFallback, 1 );
            tSolver.solve( static_cast< Nonlinear_Problem* >( nullptr ) );
            CHECK( tPrimary->mCalls == 1 );
            CHECK( tFallback->mCalls == 1 );
            CHECK( tSolver.has_converged() );

            auto tExhaustedParameters = prm::create_nonlinear_solver_parameter_list();
            tExhaustedParameters.set( "NLA_max_non_lin_solver_restarts", 5 );
            Nonlinear_Solver tExhausted( tExhaustedParameters );
            tExhausted.set_nonlinear_algorithm( tPrimary, 0 );
            CHECK_NOTHROW( tExhausted.solve( static_cast< Nonlinear_Problem* >( nullptr ) ) );
            CHECK( !tExhausted.has_converged() );
        }

        // Both overloads use the same ordering: zero restarts preserves sequences,
        // positive restarts enters later algorithms only after unsuccessful solves.
        TEST_CASE( "NLA sequences and collective failure status", "[NLASolverRegression]" )
        {
            auto             tFirst  = std::make_shared< Status_Newton >( true );
            auto             tSecond = std::make_shared< Status_Newton >( true );
            Nonlinear_Solver tSequence;
            tSequence.set_nonlinear_algorithm( tFirst, 0 );
            tSequence.set_nonlinear_algorithm( tSecond, 1 );
            tSequence.solve( static_cast< Nonlinear_Problem* >( nullptr ) );
            CHECK( tFirst->mCalls == 1 );
            CHECK( tSecond->mCalls == 1 );

            // A failure reported only on rank zero must stop all ranks together.
            tFirst->mFailRankZero = true;
            tSequence.solve( static_cast< Nonlinear_Problem* >( nullptr ) );
            CHECK( !tSequence.has_completed() );
            CHECK( tSecond->mCalls == 1 );

            auto tParameters = prm::create_nonlinear_solver_parameter_list();
            tParameters.set( "NLA_max_non_lin_solver_restarts", 1 );
            Nonlinear_Solver tFallback( tParameters );
            tFallback.set_nonlinear_algorithm( tFirst, 0 );
            tFallback.set_nonlinear_algorithm( tSecond, 1 );
            tFallback.solve( static_cast< Nonlinear_Problem* >( nullptr ) );
            CHECK( tFallback.has_converged() );
            CHECK( tSecond->mCalls == 2 );

            tFirst->mFailRankZero   = false;
            tFirst->mCompleteUpdate = true;
            tFallback.solve( static_cast< Nonlinear_Problem* >( nullptr ) );
            CHECK( tFallback.has_completed() );
            CHECK( !tFallback.has_converged() );
            CHECK( tSecond->mCalls == 2 );
        }

        // A zero-reference forward residual must permit load continuation. A
        // nonzero residual or a disabled threshold must not advance the load.
        TEST_CASE( "NLA load control handles zero reference residual", "[NLASolverRegression]" )
        {
            Nonlinear_Solver tManager;
            tManager.set_ref_norm( 0.0 );
            tManager.set_residual_norm( 0.0 );

            for ( auto tStrategy : { sol::SolverLoadControlType::Linear, sol::SolverLoadControlType::Exponential } )
            {
                auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
                tParameters.set( "NLA_load_control_strategy", tStrategy );
                tParameters.set( "NLA_load_control_factor", 0.1 );
                tParameters.set( "NLA_load_control_steps", 3 );
                tParameters.set( "NLA_load_control_relres", 1e-2 );
                Solver_Load_Control tControl( tParameters );
                real                tLoadFactor = tControl.get_initial_load_factor();

                tManager.set_residual_norm( 0.01 );
                tControl.eval( 1, &tManager, tLoadFactor );
                CHECK( tLoadFactor == Approx( 0.1 ) );

                tManager.set_residual_norm( 0.0 );
                for ( sint i = 1; i <= 3; ++i )
                {
                    tControl.eval( i, &tManager, tLoadFactor );
                }
                CHECK( tLoadFactor == Approx( 1.0 ) );

                auto tDisabledParameters = prm::create_nonlinear_algorithm_parameter_list();
                tDisabledParameters.set( "NLA_load_control_strategy", tStrategy );
                tDisabledParameters.set( "NLA_load_control_factor", 0.1 );
                tDisabledParameters.set( "NLA_load_control_steps", 3 );
                Solver_Load_Control tDisabled( tDisabledParameters );
                tLoadFactor = tDisabled.get_initial_load_factor();
                tDisabled.eval( 1, &tManager, tLoadFactor );
                CHECK( tLoadFactor == Approx( 0.1 ) );
            }
        }

        // A homogeneous adjoint must finish even when its forward configuration
        // starts at a partial load. The completed state needs no second load ramp.
        TEST_CASE( "Newton adjoint ignores forward load continuation", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            Adjoint_Input                       tInput;
            Nonlinear_Problem                   tProblem( &tInput, 0, true, sol::MapType::Epetra );
            sol::Matrix_Vector_Factory          tVectorFactory( sol::MapType::Epetra );
            std::unique_ptr< sol::Dist_Vector > tCarry( tVectorFactory.create_vector( &tInput, tProblem.get_full_vector()->get_map(), 1 ) );
            tCarry->vec_put_scalar( 0.0 );
            tInput.mCarry = tCarry.get();
            tInput.set_sensitivity_analysis_type( true );

            dla::Linear_Solver  tLinearSolver;
            dla::Solver_Factory tSolverFactory;
            tLinearSolver.set_linear_algorithm( tSolverFactory.create_solver( prm::create_linear_algorithm_parameter_list_amesos() ) );
            auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
            tParameters.set( "NLA_max_iter", 4 );
            tParameters.set( "NLA_load_control_strategy", sol::SolverLoadControlType::Linear );
            tParameters.set( "NLA_load_control_factor", 0.1 );
            tParameters.set( "NLA_load_control_steps", 15 );
            tParameters.set( "NLA_load_control_relres", 1e-2 );
            auto tNewton = std::make_shared< Newton_Solver >( tParameters );
            tNewton->set_linear_solver( &tLinearSolver );
            tNewton->set_linear_solver_for_adjoint_solve( &tLinearSolver );
            Nonlinear_Solver tManager;
            tManager.set_solver_interface( &tInput );
            tManager.set_nonlinear_algorithm( tNewton, 0 );
            tProblem.set_nonlinear_solver( &tManager );
            tManager.solve( &tProblem );

            CHECK( tManager.has_converged() );
            CHECK( tManager.get_residual_norm() == 0.0 );
            CHECK( tCarry->vec_norm2()( 0 ) == 0.0 );
            tInput.mCarry = nullptr;
        }

        // A failed correction must leave the physical solution untouched. A
        // successful configured single correction is complete, but not converged.
        TEST_CASE( "Newton rejects failed corrections", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            NLA_Solver_Interface_Proxy tInput( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );
            Nonlinear_Problem          tProblem( &tInput, 0, true, sol::MapType::Epetra );
            dla::Linear_Solver         tLinearSolver;
            tLinearSolver.set_linear_algorithm( std::make_shared< Failed_Linear_Algorithm >() );
            Nonlinear_Solver tManager;
            tManager.set_solver_interface( &tInput );
            auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
            tParameters.set( "NLA_max_iter", 1 );
            auto tNewton = std::make_shared< Newton_Solver >( tParameters );
            tNewton->set_linear_solver( &tLinearSolver );
            tManager.set_nonlinear_algorithm( tNewton, 0 );
            tManager.solve( &tProblem );
            CHECK( !tManager.has_completed() );
            Matrix< DDRMat > tSolution;
            tProblem.get_full_vector()->extract_copy( tSolution );
            CHECK( tSolution( 0 ) == 0.0 );
            CHECK( tSolution( 1 ) == 0.0 );

            dla::Solver_Factory tFactory;
            auto                tLinearParameters = prm::create_linear_algorithm_parameter_list_amesos();
            tLinearSolver.set_linear_algorithm( 0, tFactory.create_solver( tLinearParameters ) );
            tManager.solve( &tProblem );
            CHECK( tManager.has_completed() );
            CHECK( !tManager.has_converged() );
            tProblem.get_full_vector()->extract_copy( tSolution );
            CHECK( tSolution( 0 ) == Approx( 0.04 ) );
            CHECK( tSolution( 1 ) == Approx( 0.015 ) );

            // Pseudo-time monitoring measures the residual after the same single correction.
            tProblem.get_full_vector()->vec_put_scalar( 0.0 );
            tManager.set_compute_static_residual_flag( true, false );
            tManager.solve( &tProblem );
            CHECK( tManager.has_completed() );
            CHECK( !tManager.has_converged() );
            CHECK( tManager.get_static_residual_norm() >= 0.0 );
            CHECK( tManager.get_residual_norm() > 0.0 );
            tProblem.get_full_vector()->extract_copy( tSolution );
            CHECK( tSolution( 0 ) == Approx( 0.04 ) );
            CHECK( tSolution( 1 ) == Approx( 0.015 ) );
            tManager.set_compute_static_residual_flag( false, false );

            // Exhaust a genuine multi-iteration solve after the successful call.
            // Its previous completion must not survive the new failed solve.
            tProblem.get_full_vector()->vec_put_scalar( 0.0 );
            auto tExhaustedParameters = prm::create_nonlinear_algorithm_parameter_list();
            tExhaustedParameters.set( "NLA_max_iter", 2 );
            tExhaustedParameters.set( "NLA_rel_res_norm_drop", 1e-20 );
            tExhaustedParameters.set( "NLA_tot_res_norm", 1e-30 );
            auto tExhausted = std::make_shared< Newton_Solver >( tExhaustedParameters );
            tExhausted->set_linear_solver( &tLinearSolver );
            tManager.set_nonlinear_algorithm( tExhausted, 0 );
            tManager.solve( &tProblem );
            CHECK( tManager.reached_iteration_limit() );
            CHECK( !tManager.has_completed() );
        }

        // A forward Newton solve corrects inaccurate updates and may continue after an iteration
        // limit. Nothing checks a single correction or an adjoint solution, so these must fail.
        TEST_CASE( "Newton continues after a linear iteration limit", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            struct Configuration
            {
                bool mReachesLimit;
                bool mHardBreak;
                bool mAdjoint;
                sint mMaxIterations;
                bool mConverges;
            };

            const Configuration tConfiguration = GENERATE(
                    Configuration{ true, false, false, 30, true },        // forward solve, default
                    Configuration{ true, true, false, 30, false },        // limit stops on request
                    Configuration{ true, false, false, 1, false },        // single correction
                    Configuration{ true, false, true, 30, false },        // adjoint solve
                    Configuration{ false, false, false, 30, false } );    // breakdown
            CAPTURE( tConfiguration.mReachesLimit, tConfiguration.mHardBreak, tConfiguration.mAdjoint, tConfiguration.mMaxIterations );

            NLA_Solver_Interface_Proxy  tForwardInput( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );
            Adjoint_Input               tAdjointInput;
            NLA_Solver_Interface_Proxy& tInput = tConfiguration.mAdjoint ? tAdjointInput : tForwardInput;
            Nonlinear_Problem           tProblem( &tInput, 0, true, sol::MapType::Epetra );

            // The adjoint needs a nonzero right hand side, otherwise it converges without a linear solve
            sol::Matrix_Vector_Factory          tVectorFactory( sol::MapType::Epetra );
            std::unique_ptr< sol::Dist_Vector > tCarry( tVectorFactory.create_vector( &tInput, tProblem.get_full_vector()->get_map(), 1 ) );
            tCarry->vec_put_scalar( 1.0 );
            if ( tConfiguration.mAdjoint )
            {
                tAdjointInput.mCarry = tCarry.get();
                tAdjointInput.set_sensitivity_analysis_type( true );
            }

            auto tLinearParameters = prm::create_linear_solver_parameter_list();
            CHECK_FALSE( tLinearParameters.get< bool >( "DLA_hard_break" ) );
            tLinearParameters.set( "DLA_hard_break", tConfiguration.mHardBreak );
            dla::Linear_Solver tLinearSolver( tLinearParameters );
            tLinearSolver.set_linear_algorithm( std::make_shared< Limited_Linear_Algorithm >( tConfiguration.mReachesLimit ) );

            auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
            tParameters.set( "NLA_max_iter", tConfiguration.mMaxIterations );
            tParameters.set( "NLA_rel_res_norm_drop", 1e-10 );
            auto tNewton = std::make_shared< Newton_Solver >( tParameters );
            tNewton->set_linear_solver( &tLinearSolver );
            tNewton->set_linear_solver_for_adjoint_solve( &tLinearSolver );

            Nonlinear_Solver tManager;
            tManager.set_solver_interface( &tInput );
            tManager.set_nonlinear_algorithm( tNewton, 0 );
            tProblem.set_nonlinear_solver( &tManager );
            tManager.solve( &tProblem );

            CHECK( tLinearSolver.get_last_solve_status() != 0 );
            CHECK( tLinearSolver.reached_iteration_limit() == tConfiguration.mReachesLimit );
            CHECK( tManager.has_converged() == tConfiguration.mConverges );
            CHECK( tManager.has_completed() == tConfiguration.mConverges );

            // Check the solution independently of the solver status; a rejected update must not be applied
            Matrix< DDRMat > tSolution;
            tProblem.get_full_vector()->extract_copy( tSolution );
            if ( tConfiguration.mConverges )
            {
                CHECK( norm( test_residual1( 1, 1, 0.0, tSolution, 0 ) ) < 1e-9 );
            }
            else if ( !tConfiguration.mAdjoint )
            {
                CHECK( tSolution( 0 ) == 0.0 );
                CHECK( tSolution( 1 ) == 0.0 );
            }

            tAdjointInput.mCarry = nullptr;
        }

        TEST_CASE( "Newton single correction requires its target load", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            // A fixed partial load can complete. The zero-load case schedules
            // a ramp to full load only after its single correction.
            const bool                 tFixedLoad = GENERATE( false, true );
            NLA_Solver_Interface_Proxy tInput( 2, 1, 1, 1, ramp_residual, ramp_jacobian, test_topo1 );
            Nonlinear_Problem          tProblem( &tInput, 0, true, sol::MapType::Epetra );
            dla::Linear_Solver         tLinearSolver;
            dla::Solver_Factory        tFactory;
            tLinearSolver.set_linear_algorithm( tFactory.create_solver( prm::create_linear_algorithm_parameter_list_amesos() ) );

            auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
            tParameters.set( "NLA_max_iter", 1 );
            tParameters.set( "NLA_load_control_strategy", tFixedLoad ? sol::SolverLoadControlType::Constant : sol::SolverLoadControlType::Linear );
            tParameters.set( "NLA_load_control_factor", tFixedLoad ? 0.25 : 0.0 );
            tParameters.set( "NLA_load_control_steps", 1 );
            tParameters.set( "NLA_load_control_relres", 1e-2 );
            auto tNewton = std::make_shared< Newton_Solver >( tParameters );
            tNewton->set_linear_solver( &tLinearSolver );

            Nonlinear_Solver tManager;
            tManager.set_solver_interface( &tInput );
            tManager.set_nonlinear_algorithm( tNewton, 0 );
            tManager.solve( &tProblem );

            CHECK( tLinearSolver.get_last_solve_status() == 0 );
            CHECK( tManager.has_completed() == tFixedLoad );
            Matrix< DDRMat > tSolution;
            tProblem.get_full_vector()->extract_copy( tSolution );
            CHECK( tSolution( 0 ) == Approx( tFixedLoad ? 0.25 : 0.0 ) );
            CHECK( !tManager.has_converged() );
        }

        TEST_CASE( "Newton completes a load ramp from exact equilibrium", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            // R = load - x - x^2 starts at zero. The next load produces
            // a finite residual and Newton approaches equilibrium iteratively.
            NLA_Solver_Interface_Proxy tInput( 2, 1, 1, 1, ramp_residual, ramp_jacobian, test_topo1 );
            Nonlinear_Problem          tProblem( &tInput, 0, true, sol::MapType::Epetra );
            dla::Linear_Solver         tLinearSolver;
            dla::Solver_Factory        tFactory;
            tLinearSolver.set_linear_algorithm( tFactory.create_solver( prm::create_linear_algorithm_parameter_list_amesos() ) );

            auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
            tParameters.set( "NLA_max_iter", 20 );
            tParameters.set( "NLA_hard_break", true );
            tParameters.set( "NLA_load_control_strategy", sol::SolverLoadControlType::Linear );
            tParameters.set( "NLA_load_control_factor", 0.0 );
            tParameters.set( "NLA_load_control_steps", 3 );
            tParameters.set( "NLA_load_control_relres", 1e-4 );
            auto tNewton = std::make_shared< Newton_Solver >( tParameters );
            tNewton->set_linear_solver( &tLinearSolver );

            Nonlinear_Solver tManager;
            tManager.set_solver_interface( &tInput );
            tManager.set_nonlinear_algorithm( tNewton, 0 );
            tManager.solve( &tProblem );

            CHECK( tManager.has_converged() );
            CHECK( tManager.get_ref_norm() == Approx( 1.0 / 3.0 ) );
            Matrix< DDRMat > tSolution;
            tProblem.get_full_vector()->extract_copy( tSolution );
            CHECK( tSolution( 0 ) == Approx( ( std::sqrt( 5.0 ) - 1.0 ) / 2.0 ) );
        }

        // Exercise the production full-vector entry point, including NLBGS. A
        // failed subsystem must prevent later subsystems from consuming its state.
        TEST_CASE( "NLA production fallback and NLBGS failure", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            Production_Input   tInput;
            Nonlinear_Problem  tProblem( &tInput, 0, false, sol::MapType::Epetra );
            sol::SOL_Warehouse tWarehouse( &tInput );
            auto               tParameters = prm::create_nonlinear_solver_parameter_list();
            tParameters.set( "NLA_max_non_lin_solver_restarts", 1 );
            Nonlinear_Solver tFirst( tParameters );
            Nonlinear_Solver tSecond;
            auto             tFail    = std::make_shared< Status_Newton >( false );
            auto             tRecover = std::make_shared< Status_Newton >( true );
            auto             tLater   = std::make_shared< Status_Newton >( true );
            tFirst.set_solver_warehouse( &tWarehouse );
            tSecond.set_solver_warehouse( &tWarehouse );
            tFirst.set_dof_type_list( { MSI::Dof_Type::TEMP } );
            tSecond.set_dof_type_list( { MSI::Dof_Type::UX } );
            tFirst.set_nonlinear_algorithm( tFail, 0 );
            tFirst.set_nonlinear_algorithm( tRecover, 1 );
            tSecond.set_nonlinear_algorithm( tLater, 0 );
            tFirst.solve( tProblem.get_full_vector() );
            CHECK( tFirst.has_completed() );
            CHECK( tFail->mCalls == 1 );
            CHECK( tRecover->mCalls == 1 );

            // Exhaust the fallback, then verify that forward and adjoint sweeps stop.
            tRecover->mHardFailure = true;
            auto tBlockParameters  = prm::create_nonlinear_algorithm_parameter_list();
            tBlockParameters.set( "NLA_max_iter", 1 );
            auto             tBlock = std::make_shared< NonLinBlockGaussSeidel >( tBlockParameters );
            Nonlinear_Solver tOuter;
            tOuter.set_solver_warehouse( &tWarehouse );
            tOuter.set_nonlinear_algorithm( tBlock, 0 );
            tOuter.set_dof_type_list( { MSI::Dof_Type::TEMP } );
            tOuter.set_dof_type_list( { MSI::Dof_Type::UX } );
            tOuter.set_sub_nonlinear_solver( &tFirst );
            tOuter.set_sub_nonlinear_solver( &tSecond );
            tOuter.solve( tProblem.get_full_vector() );
            CHECK( !tOuter.has_completed() );
            CHECK( tLater->mCalls == 0 );

            tOuter.mNonLinearSubSolverList( 0 ) = &tSecond;
            tOuter.mNonLinearSubSolverList( 1 ) = &tFirst;
            tInput.set_sensitivity_analysis_type( true );
            tOuter.solve( tProblem.get_full_vector() );
            CHECK( !tOuter.has_completed() );
            CHECK( tLater->mCalls == 0 );
        }

        TEST_CASE( "NLBGS retries an exhausted pseudo-time block", "[NLASolverRegression]" )
        {
            if ( par_size() != 1 )
            {
                return;
            }

            Pseudo_Time_Input  tInput;
            Nonlinear_Problem  tProblem( &tInput, 0, false, sol::MapType::Epetra );
            sol::SOL_Warehouse tWarehouse( &tInput );
            auto               tInnerAlgorithm = std::make_shared< Pseudo_Time_Block >();
            Nonlinear_Solver   tInner;
            tInner.set_solver_warehouse( &tWarehouse );
            tInner.set_dof_type_list( { MSI::Dof_Type::TEMP } );
            tInner.set_nonlinear_algorithm( tInnerAlgorithm, 0 );

            // The first block solve grows the step to two. The second
            // exhausts its iteration budget, so Expur retries at step one.
            auto tParameters = prm::create_nonlinear_algorithm_parameter_list();
            tParameters.set( "NLA_max_iter", 4 );
            tParameters.set( "NLA_pseudo_time_control_strategy", sol::SolverPseudoTimeControlType::Expur );
            tParameters.set( "NLA_pseudo_time_constant", 1.0 );
            tParameters.set( "NLA_pseudo_time_residual_factor", 2.0 );
            tParameters.set( "NLA_pseudo_time_residual_exponent", 0.5 );
            tParameters.set( "NLA_pseudo_time_rel_res_norm_update", 2.0 );
            tParameters.set( "NLA_pseudo_time_rel_res_norm_drop", 0.75 );
            tParameters.set( "NLA_pseudo_time_max_num_steps", 10 );

            Nonlinear_Solver tOuter;
            tOuter.set_solver_warehouse( &tWarehouse );
            tOuter.set_dof_type_list( { MSI::Dof_Type::TEMP } );
            tOuter.set_nonlinear_algorithm( std::make_shared< NonLinBlockGaussSeidel >( tParameters ), 0 );
            tOuter.set_sub_nonlinear_solver( &tInner );
            tOuter.solve( tProblem.get_full_vector() );

            CHECK( tOuter.has_converged() );
            REQUIRE( tInnerAlgorithm->mSteps.size() == 3 );
            CHECK( tInnerAlgorithm->mSteps( 0 ) == Approx( 1.0 ) );
            CHECK( tInnerAlgorithm->mSteps( 1 ) == Approx( 2.0 ) );
            CHECK( tInnerAlgorithm->mSteps( 2 ) == Approx( 1.0 ) );
        }

        TEST_CASE( "Newton Solver Test 1", "[NLA],[NLA_Test1]" )
        {
            if ( par_size() == 1 )
            {
                /*!
                 * <b> Step 1: Create proxy interface and nonlinear solver </b>
                 */

                /*!
                 * Build linear solver interface. For testing we use the well known, non-convex "Rosenbrock" benchmark function. <br>
                 * Rosenbrock, H.H. (1960). "An automatic method for finding the greatest or least value of a function". The Computer Journal. 3 (3): 175–184
                 *
                 * The nonlinear problem is stated as followed.
                 * \f[ R = \begin{bmatrix} 0.4 -10x_1   -0.4x_2^3+5x_2^2 \\ 0.15-0.4x_1^3+3x_1^2  -10x_2 \\ \end{bmatrix} = 0 \f]
                 *
                 * Therfore the corresponding linearized system can be stated as followed.
                 *
                 *    \f[ \begin{bmatrix} 10 & 1.2x_1^2-6X_1 \\ 1.2x_2^2-10x_2 & 10 \\ \end{bmatrix}
                 *    \begin{bmatrix} x_1 \\ x_2 \\ \end{bmatrix} =
                 *    \begin{bmatrix} 0.4 -10x_1   -0.4x_2^3+5x_2^2 \\ 0.15-0.4x_1^3+3x_1^2  -10x_2 \\ \end{bmatrix} \f]
                 *
                 * \code{.cpp}
                 * // Inputs are NLA_Solver_Interface_Proxy( Number of Dofs,
                 * //                                        Number of elements,
                 * //                                        Dummy,
                 * //                                        Dummy,
                 * //                                        Residual function pointer,
                 * //                                        Jacobian function pointer,
                 * //                                        Topology function pointer );
                 * Solver_Interface * tSolverInput = new NLA_Solver_Interface_Proxy( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );
                 * \endcode
                 */
                Solver_Interface* tSolverInput = new NLA_Solver_Interface_Proxy( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );

                /*!
                 * specify linear solver and create linear solver manager
                 *
                 * \code{.cpp}
                 * dla::Linear_Solver * tLinSolManager = new dla::Linear_Solver();
                 * Nonlinear_Solver  tNonLinSolManager;
                 * \endcode
                 */

                dla::Linear_Solver* tLinSolManager = new dla::Linear_Solver();
                Nonlinear_Solver    tNonLinSolManager;
                tNonLinSolManager.set_solver_interface( tSolverInput );

                /*!
                 * Create nonlinear problem class
                 *
                 * \code{.cpp}
                 * Nonlinear_Problem * tNonlinearProblem = new Nonlinear_Problem( tSolverInput );
                 * \endcode
                 */
                Nonlinear_Problem* tNonlinearProblem = new Nonlinear_Problem( tSolverInput );

                /*!
                 * Set nonlinear solver parameters
                 *
                 * \code{.cpp}
                 * tNonlinearSolverParameterList.set( "NLA_max_iter", 10 );
                 * tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                 * tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                 * tNonlinearSolverParameterList.set( "NLA_rebuild_jacobian", true );
                 * \endcode
                 */
                Parameter_List tNonlinearSolverParameterList = prm::create_nonlinear_algorithm_parameter_list();
                tNonlinearSolverParameterList.set( "NLA_max_iter", 10 );
                tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                tNonlinearSolverParameterList.set( "NLA_rebuild_jacobian", true );

                /*!
                 * Create nonlinear solver factory. Build nonlinear solver.
                 *
                 * \code{.cpp}
                 * Nonlinear_Solver_Factory tNonlinFactory;
                 * std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm = tNonlinFactory.create_nonlinear_solver( NonlinearSolverType::NEWTON_SOLVER );
                 *
                 * tNonlLinSolverAlgorithm->set_linear_solver( tLinSolManager );
                 * \endcode
                 */
                Nonlinear_Solver_Factory               tNonlinFactory;
                std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm = tNonlinFactory.create_nonlinear_solver( tNonlinearSolverParameterList );
                tNonlLinSolverAlgorithm->set_linear_solver( tLinSolManager );
                tNonLinSolManager.set_nonlinear_algorithm( tNonlLinSolverAlgorithm, 0 );

                /*!
                 * Set linear solver options
                 *
                 * \code{.cpp}
                 * Parameter_List tLinearSolverParameterList1 = prm::create_linear_algorithm_parameter_list_aztec();
                 * tLinearSolverParameterList1.set( "AZ_diagnostics", AZ_none );
                 * tLinearSolverParameterList1.set( "AZ_output", AZ_none );
                 * Parameter_List tLinearSolverParameterList2 = prm::create_linear_algorithm_parameter_list_aztec();
                 * tLinearSolverParameterList2.set( "AZ_solver", AZ_gmres );
                 * tLinearSolverParameterList2.set( "AZ_precond", AZ_dom_decomp );
                 * \endcode
                 */
                Parameter_List tLinearSolverParameterList1 = prm::create_linear_algorithm_parameter_list_aztec();
                tLinearSolverParameterList1.set( "AZ_diagnostics", AZ_none );
                tLinearSolverParameterList1.set( "AZ_output", AZ_none );
                Parameter_List tLinearSolverParameterList2 = prm::create_linear_algorithm_parameter_list_aztec();
                tLinearSolverParameterList2.set( "AZ_solver", AZ_gmres );
                tLinearSolverParameterList2.set( "AZ_precond", AZ_dom_decomp );

                /*!
                 * Build linear solver factory and linear solvers.
                 *
                 * \code{.cpp}
                 * dla::Solver_Factory  tSolFactory;
                 * std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( sol::SolverType::AZTEC_IMPL );
                 * std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( sol::SolverType::AZTEC_IMPL );
                 * \endcode
                 */
                dla::Solver_Factory                             tSolFactory;
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( tLinearSolverParameterList1 );
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( tLinearSolverParameterList2 );

                /*!
                 * Set linear solver to linear solver manager
                 *
                 * \code{.cpp}
                 * tLinSolManager->set_linear_algorithm( 0, tLinSolver1 );
                 * tLinSolManager->set_linear_algorithm( 1, tLinSolver2 );
                 * \endcode
                 */
                tLinSolManager->set_linear_algorithm( 0, tLinSolver1 );
                tLinSolManager->set_linear_algorithm( 1, tLinSolver2 );

                /*!
                 * <b> Step 2: Solve nonlinear system </b>
                 */

                /*!
                 * Solve nonlinear system, passing in the nonlinear problem
                 *
                 * \code{.cpp}
                 * tNonLinSolManager.solve( tNonlinearProblem );
                 * \endcode
                 */
                tNonLinSolManager.solve( tNonlinearProblem );

                /*!
                 * Get Solution
                 *
                 * \code{.cpp}
                 * Matrix< DDSMat > tGlobalIndExtract( 2, 1, 0);
                 * tGlobalIndExtract( 1, 0 ) = 1;
                 * Matrix< DDRMat > tMyValues;
                 *
                 * tNonlLinSolverAlgorithm->extract_my_values( 2, tGlobalIndExtract, 0, tMyValues);
                 * \endcode
                 */
                Matrix< DDSMat > tGlobalIndExtract( 2, 1, 0 );
                tGlobalIndExtract( 1, 0 ) = 1;
                Vector< Matrix< DDRMat > > tMyValues;

                tNonlLinSolverAlgorithm->extract_my_values( 2, tGlobalIndExtract, 0, tMyValues );

                CHECK( equal_to( tMyValues( 0 )( 0, 0 ), 0.04011965, 1.0e+08 ) );
                CHECK( equal_to( tMyValues( 0 )( 1, 0 ), 0.0154803, 1.0e+08 ) );

                delete ( tNonlinearProblem );
                delete ( tLinSolManager );
                delete ( tSolverInput );
            }
        }

        //------------------------------------------------------------------------------

        TEST_CASE( "Newton Solver Test Amesos", "[NLA],[NLA_Test_Amesos]" )
        {
            if ( par_size() == 1 )
            {
                Solver_Interface* tSolverInput = new NLA_Solver_Interface_Proxy( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );

                dla::Linear_Solver* tLinSolManager = new dla::Linear_Solver();
                Nonlinear_Solver    tNonLinSolManager;
                tNonLinSolManager.set_solver_interface( tSolverInput );

                Nonlinear_Problem* tNonlinearProblem = new Nonlinear_Problem( tSolverInput );

                Nonlinear_Solver_Factory tNonlinFactory;

                Parameter_List tNonlinearSolverParameterList = prm::create_nonlinear_algorithm_parameter_list();
                tNonlinearSolverParameterList.set( "NLA_max_iter", 10 );
                tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                tNonlinearSolverParameterList.set( "NLA_rebuild_jacobian", true );
                std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm =
                        tNonlinFactory.create_nonlinear_solver( tNonlinearSolverParameterList );

                tNonlLinSolverAlgorithm->set_linear_solver( tLinSolManager );
                tNonLinSolManager.set_nonlinear_algorithm( tNonlLinSolverAlgorithm, 0 );

                dla::Solver_Factory tSolFactory;

                Parameter_List tLinearSolverParameterList = prm::create_linear_algorithm_parameter_list_amesos();
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( tLinearSolverParameterList );
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( tLinearSolverParameterList );

                tLinSolManager->set_linear_algorithm( 0, tLinSolver1 );
                tLinSolManager->set_linear_algorithm( 1, tLinSolver2 );

                tNonLinSolManager.solve( tNonlinearProblem );

                Matrix< DDSMat > tGlobalIndExtract( 2, 1, 0 );
                tGlobalIndExtract( 1, 0 ) = 1;
                Vector< Matrix< DDRMat > > tMyValues;

                tNonlLinSolverAlgorithm->extract_my_values( 2, tGlobalIndExtract, 0, tMyValues );

                CHECK( equal_to( tMyValues( 0 )( 0, 0 ), 0.04011965, 1.0e+08 ) );
                CHECK( equal_to( tMyValues( 0 )( 1, 0 ), 0.0154803, 1.0e+08 ) );

                delete ( tNonlinearProblem );
                delete ( tLinSolManager );
                delete ( tSolverInput );
            }
        }

        //------------------------------------------------------------------------------

#ifdef MORIS_HAVE_PETSC
        TEST_CASE( "Newton Solver Test Petsc", "[NLA],[NLA_Test_Petsc]" )
        {
            if ( par_size() == 1 )
            {
                Solver_Interface* tSolverInput = new NLA_Solver_Interface_Proxy( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );

                dla::Linear_Solver tLinSolManager;
                Nonlinear_Solver   tNonLinSolManager;
                tNonLinSolManager.set_solver_interface( tSolverInput );

                Nonlinear_Problem tNonlinearProblem( tSolverInput, 0, true, sol::MapType::Petsc );

                Parameter_List tNonlinearSolverParameterList = prm::create_nonlinear_algorithm_parameter_list();
                tNonlinearSolverParameterList.set( "NLA_max_iter", 10 );
                tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                tNonlinearSolverParameterList.set( "NLA_rebuild_jacobian", true );
                Nonlinear_Solver_Factory               tNonlinFactory;
                std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm =
                        tNonlinFactory.create_nonlinear_solver( tNonlinearSolverParameterList );

                tNonlLinSolverAlgorithm->set_linear_solver( &tLinSolManager );

                tNonLinSolManager.set_nonlinear_algorithm( tNonlLinSolverAlgorithm, 0 );

                dla::Solver_Factory tSolFactory;
                Parameter_List tLinearSolverParameterList = prm::create_linear_algorithm_parameter_list_petsc();
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( tLinearSolverParameterList );
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( tLinearSolverParameterList );

                tLinSolManager.set_linear_algorithm( 0, tLinSolver1 );
                tLinSolManager.set_linear_algorithm( 1, tLinSolver2 );

                tNonLinSolManager.solve( &tNonlinearProblem );

                Matrix< DDSMat > tGlobalIndExtract( 2, 1, 0 );
                tGlobalIndExtract( 1, 0 ) = 1;
                Vector< Matrix< DDRMat > > tMyValues;

                tNonlLinSolverAlgorithm->extract_my_values( 2, tGlobalIndExtract, 0, tMyValues );

                CHECK( equal_to( tMyValues( 0 )( 0, 0 ), 0.04011965, 1.0e+08 ) );
                CHECK( equal_to( tMyValues( 0 )( 1, 0 ), 0.0154803, 1.0e+08 ) );

                //        delete( tNonlinearProblem );
                delete ( tSolverInput );
            }
        }
#endif
        //------------------------------------------------------------------------------

        TEST_CASE( "Newton Solver Test InvResidual Relaxation", "[NLA],[NLA_Test_InvResidual_Relaxation]" )
        {
            if ( par_size() == 1 )
            {
                Solver_Interface* tSolverInput = new NLA_Solver_Interface_Proxy( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );

                dla::Linear_Solver* tLinSolManager = new dla::Linear_Solver();
                Nonlinear_Solver    tNonLinSolManager;
                tNonLinSolManager.set_solver_interface( tSolverInput );

                Nonlinear_Problem* tNonlinearProblem = new Nonlinear_Problem( tSolverInput );

                Parameter_List tNonlinearSolverParameterList = prm::create_nonlinear_algorithm_parameter_list();
                tNonlinearSolverParameterList.set( "NLA_max_iter", 20 );
                tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                tNonlinearSolverParameterList.set( "NLA_rebuild_jacobian", true );
                tNonlinearSolverParameterList.set( "NLA_relaxation_strategy", static_cast< uint >( sol::SolverRelaxationType::InvResNorm ) );
                tNonlinearSolverParameterList.set( "NLA_relaxation_parameter", 0.95 );
                Nonlinear_Solver_Factory               tNonlinFactory;
                std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm =
                        tNonlinFactory.create_nonlinear_solver( tNonlinearSolverParameterList );

                tNonlLinSolverAlgorithm->set_linear_solver( tLinSolManager );

                tNonLinSolManager.set_nonlinear_algorithm( tNonlLinSolverAlgorithm, 0 );

                Parameter_List tLinearSolverParameterList = prm::create_linear_algorithm_parameter_list_amesos();
                dla::Solver_Factory                             tSolFactory;
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( tLinearSolverParameterList );
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( tLinearSolverParameterList );

                tLinSolManager->set_linear_algorithm( 0, tLinSolver1 );
                tLinSolManager->set_linear_algorithm( 1, tLinSolver2 );

                tNonLinSolManager.solve( tNonlinearProblem );

                Matrix< DDSMat > tGlobalIndExtract( 2, 1, 0 );
                tGlobalIndExtract( 1, 0 ) = 1;
                Vector< Matrix< DDRMat > > tMyValues;

                tNonlLinSolverAlgorithm->extract_my_values( 2, tGlobalIndExtract, 0, tMyValues );

                CHECK( equal_to( tMyValues( 0 )( 0, 0 ), 0.04011965, 1.0e+08 ) );
                CHECK( equal_to( tMyValues( 0 )( 1, 0 ), 0.0154803, 1.0e+08 ) );

                delete ( tNonlinearProblem );
                delete ( tLinSolManager );
                delete ( tSolverInput );
            }
        }

        //------------------------------------------------------------------------------

        TEST_CASE( "Newton Solver Test InvResidual Adaptive Relaxation", "[NLA],[NLA_Test_InvResidual_Adaptive_Relaxation]" )
        {
            if ( par_size() == 1 )
            {
                Solver_Interface* tSolverInput = new NLA_Solver_Interface_Proxy( 2, 1, 1, 1, test_residual1, test_jacobian1, test_topo1 );

                dla::Linear_Solver* tLinSolManager = new dla::Linear_Solver();
                Nonlinear_Solver    tNonLinSolManager;
                tNonLinSolManager.set_solver_interface( tSolverInput );

                Nonlinear_Problem* tNonlinearProblem = new Nonlinear_Problem( tSolverInput );

                Parameter_List tNonlinearSolverParameterList = prm::create_nonlinear_algorithm_parameter_list();
                tNonlinearSolverParameterList.set( "NLA_max_iter", 20 );
                tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                tNonlinearSolverParameterList.set( "NLA_rebuild_jacobian", true );
                tNonlinearSolverParameterList.set( "NLA_relaxation_strategy", static_cast< uint >( sol::SolverRelaxationType::InvResNormAdaptive ) );
                tNonlinearSolverParameterList.set( "NLA_relaxation_parameter", 1.0 );
                tNonlinearSolverParameterList.set( "NLA_relaxation_damping", 0.95 );
                Nonlinear_Solver_Factory               tNonlinFactory;
                std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm =
                        tNonlinFactory.create_nonlinear_solver( tNonlinearSolverParameterList );

                tNonlLinSolverAlgorithm->set_linear_solver( tLinSolManager );

                tNonLinSolManager.set_nonlinear_algorithm( tNonlLinSolverAlgorithm, 0 );

                Parameter_List tLinearSolverParameterList = prm::create_linear_algorithm_parameter_list_amesos();
                dla::Solver_Factory                             tSolFactory;
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( tLinearSolverParameterList );
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( tLinearSolverParameterList );

                tLinSolManager->set_linear_algorithm( 0, tLinSolver1 );
                tLinSolManager->set_linear_algorithm( 1, tLinSolver2 );

                tNonLinSolManager.solve( tNonlinearProblem );

                Matrix< DDSMat > tGlobalIndExtract( 2, 1, 0 );
                tGlobalIndExtract( 1, 0 ) = 1;
                Vector< Matrix< DDRMat > > tMyValues;

                tNonlLinSolverAlgorithm->extract_my_values( 2, tGlobalIndExtract, 0, tMyValues );

                CHECK( equal_to( tMyValues( 0 )( 0, 0 ), 0.04011965, 1.0e+08 ) );
                CHECK( equal_to( tMyValues( 0 )( 1, 0 ), 0.0154803, 1.0e+08 ) );

                delete ( tNonlinearProblem );
                delete ( tLinSolManager );
                delete ( tSolverInput );
            }
        }

        //------------------------------------------------------------------------------

        TEST_CASE( "Newton Solver Test 2", "[NLA],[NLA_Bratu]" )
        {
            if ( par_size() == 4 )
            {
                moris::sint tNumDofsInXandY = 400;
                moris::uint tNumDofs        = ( moris::uint )( tNumDofsInXandY * tNumDofsInXandY );
                moris::uint tNumElements    = tNumDofs / par_size();

                /*!
                 * <b> Step 1: Create proxy interface and nonlinear solver </b>
                 */

                /*!
                 * Build linear solver interface. For testing we use the well known, Bratu problem. <br>
                 * Bratu, G. (1914). "Sur les équations intégrales non linéaires". Bulletin de la S. M. F. tome 42: 113–142 <br>
                 * Mohsen, A. (2014). "A simple solution of the Bratu problem". Computer and Mathematics with Applications. 67: 26–33
                 *
                 *  The Bratu problem is used as a solid fuel ignition (SFI) problem. This problem is modeled by the partial differential equation
                 *
                 *  \f[ \Delta u - \lambda e^u = 0 \qquad on \quad \Omega: 0< x,y < 1 \f]
                 *
                 *  with boundary conditions:
                 *
                 *  \f[ u = 0 \quad on \quad \delta \Omega\f]
                 *
                 * \code{.cpp}
                 * // Inputs are NLA_Solver_Interface_Proxy( Number of Dofs,
                 * //                                        Number of elements,
                 * //                                        Number nodes in X,
                 * //                                        Number nodes in Y,
                 * //                                        Residual function pointer,
                 * //                                        Jacobian function pointer,
                 * //                                        Topology function pointer );
                 * Solver_Interface * tSolverInput = new NLA_Solver_Interface_Proxy( tNumDofs, tNumElements, tNumDofsInXandY, tNumDofsInXandY, test_residual_bratu, test_jacobian_bratu, test_topo_bratu );
                 * \endcode
                 */
                Solver_Interface* tSolverInput = new NLA_Solver_Interface_Proxy(
                        tNumDofs,
                        tNumElements,
                        tNumDofsInXandY,
                        tNumDofsInXandY,
                        test_residual_bratu,
                        test_jacobian_bratu,
                        test_topo_bratu );

                /*!
                 * Build linear solver
                 *
                 * \code{.cpp}
                 * dla::Linear_Solver * tLinSolManager = new dla::Linear_Solver();
                 * \endcode
                 */
                dla::Linear_Solver* tLinSolManager = new dla::Linear_Solver();
                Nonlinear_Solver    tNonLinSolManager;
                tNonLinSolManager.set_solver_interface( tSolverInput );

                /*!
                 * Create nonlinear problem class
                 *
                 * \code{.cpp}
                 * Nonlinear_Problem * tNonlinearProblem = new Nonlinear_Problem( tSolverInput );
                 * \endcode
                 */
                Nonlinear_Problem* tNonlinearProblem = new Nonlinear_Problem( tSolverInput );

                /*!
                 * Create nonlinear solver factory. Build nonlinear solver.
                 *
                 * \code{.cpp}
                 * Nonlinear_Solver_Factory tNonlinFactory;
                 * std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm = tNonlinFactory.create_nonlinear_solver( NonlinearSolverType::NEWTON_SOLVER );
                 * \endcode
                 */
                Nonlinear_Solver_Factory               tNonlinFactory;
                std::shared_ptr< Nonlinear_Algorithm > tNonlLinSolverAlgorithm =
                        tNonlinFactory.create_nonlinear_solver();

                /*!
                 * Assign linear solver manager to nonlinear solver
                 *
                 * \code{.cpp}
                 * NonLinSolver->set_linear_solver( tLinSolManager );
                 * \endcode
                 */
                tNonlLinSolverAlgorithm->set_linear_solver( tLinSolManager );
                /*!
                 * Set nonlinear solver parameters
                 *
                 * \code{.cpp}
                 * Parameter_List tNonlinearSolverParameterList = prm::create_nonlinear_algorithm_parameter_list();
                 * tNonlinearSolverParameterList.set( "NLA_max_iter", 20 );
                 * tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                 * tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                 * tNonLinSolManager.set_nonlinear_algorithm( tNonlLinSolverAlgorithm, 0 );
                 * \endcode
                 */
                Parameter_List tNonlinearSolverParameterList = prm::create_nonlinear_algorithm_parameter_list();
                tNonlinearSolverParameterList.set( "NLA_max_iter", 20 );
                tNonlinearSolverParameterList.set( "NLA_hard_break", false );
                tNonlinearSolverParameterList.set( "NLA_max_lin_solver_restarts", 2 );
                tNonLinSolManager.set_nonlinear_algorithm( tNonlLinSolverAlgorithm, 0 );

                /*!
                 * Build linear solver factory and linear solvers.
                 *
                 * \code{.cpp}
                 * dla::Solver_Factory  tSolFactory;
                 * std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( sol::SolverType::AZTEC_IMPL );
                 * std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( sol::SolverType::AZTEC_IMPL );
                 * \endcode
                 */
                dla::Solver_Factory                             tSolFactory;
                Parameter_List tLinearSolverParameterList1 = prm::create_linear_algorithm_parameter_list_amesos();
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver1 = tSolFactory.create_solver( tLinearSolverParameterList1 );
                Parameter_List tLinearSolverParameterList2 = prm::create_linear_algorithm_parameter_list_aztec();
                std::shared_ptr< dla::Linear_Solver_Algorithm > tLinSolver2 = tSolFactory.create_solver( tLinearSolverParameterList2 );

                /*!
                 * Set linear solver options
                 *
                 * \code{.cpp}
                 * tLinSolver2->set_param("AZ_solver") = AZ_gmres;
                 * tLinSolver2->set_param("AZ_precond") = AZ_dom_decomp;
                 * tLinSolver1->set_param("AZ_pre_calc") = AZ_reuse;
                 * tLinSolver1->set_param("AZ_keep_info") = 1;
                 * \endcode
                 */
                //        tLinSolver1->set_param("AZ_diagnostics") = AZ_none;
                //        tLinSolver1->set_param("AZ_output") = AZ_none;
                //        tLinSolver1->set_param("AZ_keep_info") = 1;
                //        //tLinSolver1->set_param("AZ_pre_calc") = AZ_reuse;
                //        tLinSolver1->set_param("AZ_graph_fill") = 5;
                //
                //        tLinSolver1->set_param("ml_prec_type") = "SA";
                // tLinSolver1->set_param("prec_reuse") = true;

                /*!
                 * Set linear solver to linear solver manager
                 *
                 * \code{.cpp}
                 * tLinSolManager->set_linear_algorithm( 0, tLinSolver1 );
                 * tLinSolManager->set_linear_algorithm( 1, tLinSolver2 );
                 * \endcode
                 */
                tLinSolManager->set_linear_algorithm( 0, tLinSolver1 );
                tLinSolManager->set_linear_algorithm( 1, tLinSolver2 );

                /*!
                 * Solve nonlinear system, passing in the nonlinear problem
                 *
                 * \code{.cpp}
                 * tNonLinSolManager.solve( tNonlinearProblem );
                 * \endcode
                 */
                tNonLinSolManager.solve( tNonlinearProblem );

                Matrix< DDSMat > tGlobalIndExtract( 6, 1, 1046 );
                tGlobalIndExtract( 1, 0 ) = 13077;
                tGlobalIndExtract( 2, 0 ) = 15089;
                tGlobalIndExtract( 3, 0 ) = 1032;
                tGlobalIndExtract( 4, 0 ) = 777;
                tGlobalIndExtract( 5, 0 ) = 9999;
                Vector< Matrix< DDRMat > > tMyValues;

                tNonlinearProblem->extract_my_values( 6, tGlobalIndExtract, 0, tMyValues );

                if ( par_rank() == 0 )
                {
                    CHECK( equal_to( tMyValues( 0 )( 0, 0 ), 0.00354517, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 1, 0 ), 0.0470188, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 2, 0 ), 0.05089045, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 3, 0 ), 0.00361458, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 4, 0 ), 0.000600491, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 5, 0 ), 0.0, 1.0e+08 ) );
                }
                if ( par_rank() == 2 )
                {
                    CHECK( equal_to( tMyValues( 0 )( 0, 0 ), 0.00354517, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 1, 0 ), 0.0470188, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 2, 0 ), 0.05089045, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 3, 0 ), 0.00361458, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 4, 0 ), 0.000600491, 1.0e+08 ) );
                    CHECK( equal_to( tMyValues( 0 )( 5, 0 ), 0.0, 1.0e+08 ) );
                }
            }
        }
    }    // namespace NLA
}    // namespace moris
