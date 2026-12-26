/* Copyright (c) 2026 University of Colorado. Licensed under the MIT license. */

#include "catch.hpp"
#include <memory>

#include "cl_Communication_Tools.hpp"
#include "cl_FEM_Enums.hpp"
#include "cl_Matrix.hpp"
#include "cl_MSI_Dof_Type_Enums.hpp"
#include "cl_Vector.hpp"
#include "cl_NLA_Newton_Solver.hpp"
#include "cl_NLA_Nonlinear_Solver.hpp"
#include "cl_SOL_Warehouse.hpp"
#include "cl_TSA_Monolithic_Time_Solver.hpp"
#include "cl_TSA_Solver_Interface_Proxy2.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "fn_PRM_SOL_Parameters.hpp"

namespace moris::tsa
{
    namespace
    {
        // One independent DOF per rank avoids borrowing any physical mesh state.
        class Failure_Input : public TSA_Solver_Interface_Proxy_II
        {
          public:
            using TSA_Solver_Interface_Proxy_II::get_element_topology;

            uint mCommits    = 0;
            uint mIQIs       = 0;
            uint mGradients  = 0;
            uint mAdvances   = 0;
            bool mHasHistory = true;

            uint get_num_eigen_vectors() override
            {
                return 0;
            }

            fem::Element_Type get_set_type( uint ) override
            {
                return fem::Element_Type::BULK;
            }

            uint get_num_my_dofs() override
            {
                return 1;
            }

            Matrix< DDSMat > get_my_local_global_map() override
            {
                return { { static_cast< sint >( par_rank() ) } };
            }

            Matrix< DDSMat > get_my_local_global_map( const Vector< MSI::Dof_Type >& ) override
            {
                return this->get_my_local_global_map();
            }

            Matrix< DDSMat > get_my_local_global_overlapping_map() override
            {
                return this->get_my_local_global_map();
            }

            Matrix< DDSMat > get_my_local_global_overlapping_map( const Vector< MSI::Dof_Type >& ) override
            {
                return this->get_my_local_global_map();
            }

            Matrix< DDUMat > get_constrained_Ids() override
            {
                return {};
            }

            void get_element_topology( const uint&, const uint&, Matrix< DDSMat >& aIds ) override
            {
                aIds = this->get_my_local_global_map();
            }

            void set_solution_vector( sol::Dist_Vector* ) override
            {
                // No assembly callback consumes a borrowed forward vector.
            }

            void set_solution_vector_prev_time_step( sol::Dist_Vector* ) override
            {
                // The mock algorithm does not evaluate a temporal residual.
            }

            void set_adjoint_solution_vector( sol::Dist_Vector* ) override
            {
                // Sensitivity storage belongs to Time_Solver.
            }

            void set_previous_adjoint_solution_vector( sol::Dist_Vector* ) override
            {
                // No callback consumes a later-slab adjoint in this fixture.
            }

            void set_adjoint_time_coupling( sol::Dist_Vector* ) override
            {
                // The failing adjoint must stop before temporal-carry assembly.
            }

            void commit_time_history( bool aConverged ) override
            {
                if ( mHasHistory )
                {
                    MORIS_ERROR( aConverged, "Unconverged slab cannot commit history." );
                    ++mCommits;
                }
            }

            void compute_IQI() override
            {
                ++mIQIs;
            }

            void postmultiply_implicit_dQds() override
            {
                ++mGradients;
            }

            void update_problem() override
            {
                ++mAdvances;
            }
        };

        class Failure_Algorithm : public NLA::Newton_Solver
        {
          public:
            uint mCalls        = 0;
            uint mFailOnCall   = 0;
            bool mSingleUpdate = false;

            Failure_Algorithm()
                    : Newton_Solver( prm::create_nonlinear_algorithm_parameter_list() )
            {
            }

            void solver_nonlinear_system( NLA::Nonlinear_Problem* ) override
            {
                ++mCalls;
                if ( mCalls == mFailOnCall && par_rank() == 0 )
                {
                    mMyNonLinSolverManager->set_solve_failed();
                }
                else if ( mSingleUpdate )
                {
                    mMyNonLinSolverManager->set_solve_completed();
                }
                else
                {
                    mMyNonLinSolverManager->set_converged( true );
                }
            }
        };
    }    // namespace

    // A failed second slab must leave only the first accepted history/IQI and
    // state advance. The rank-zero failure must stop every MPI rank together.
    TEST_CASE( "TSA rejects failed forward slabs", "[TSASolverRegression]" )
    {
        Failure_Input         tInput;
        sol::SOL_Warehouse    tWarehouse( &tInput );
        NLA::Nonlinear_Solver tNonlinear;
        tNonlinear.set_solver_warehouse( &tWarehouse );
        tNonlinear.set_dof_type_list( { MSI::Dof_Type::TEMP } );
        auto tAlgorithm = std::make_shared< Failure_Algorithm >();
        tNonlinear.set_nonlinear_algorithm( tAlgorithm, 0 );

        auto tParameters = prm::create_time_solver_algorithm_parameter_list();
        tParameters.set( "TSA_Num_Time_Steps", 3 );
        tParameters.set( "TSA_Time_Frame", 3.0 );
        auto tMonolithic = std::make_shared< Monolithic_Time_Solver >( tParameters );
        tMonolithic->set_nonlinear_solver( &tNonlinear );
        Time_Solver tSolver;
        tSolver.set_solver_warehouse( &tWarehouse );
        tSolver.set_time_solver_algorithm( tMonolithic );
        tSolver.set_dof_type_list( { MSI::Dof_Type::TEMP } );

        SECTION( "A failed linear correction stops the second slab" )
        {
            tAlgorithm->mFailOnCall = 2;
            CHECK_THROWS( tSolver.solve() );
            CHECK( tAlgorithm->mCalls == 2 );
            CHECK( !tNonlinear.has_completed() );
            CHECK( tInput.mCommits == 1 );
            CHECK( tInput.mIQIs == 1 );
            CHECK( tInput.mAdvances == 1 );
        }

        SECTION( "History requires nonlinear convergence" )
        {
            tAlgorithm->mSingleUpdate = true;
            CHECK_THROWS( tSolver.solve() );
            CHECK( tAlgorithm->mCalls == 1 );
            CHECK( tNonlinear.has_completed() );
            CHECK( !tNonlinear.has_converged() );
            CHECK( tInput.mCommits == 0 );
            CHECK( tInput.mIQIs == 0 );
            CHECK( tInput.mAdvances == 0 );
        }

        SECTION( "A single update can advance a slab without history" )
        {
            tInput.mHasHistory        = false;
            tAlgorithm->mSingleUpdate = true;
            REQUIRE_NOTHROW( tSolver.solve() );
            CHECK( tAlgorithm->mCalls == 3 );
            CHECK( tInput.mCommits == 0 );
            CHECK( tInput.mIQIs == 3 );
            CHECK( tInput.mAdvances == 3 );
        }
    }

    // A failed reverse solve must stop before any gradient/carry accumulation.
    // The successful forward trajectory supplies the usual time-solver storage.
    TEST_CASE( "TSA rejects failed adjoint slabs", "[TSASolverRegression]" )
    {
        Failure_Input         tInput;
        sol::SOL_Warehouse    tWarehouse( &tInput );
        NLA::Nonlinear_Solver tForward;
        NLA::Nonlinear_Solver tAdjoint;
        tForward.set_solver_warehouse( &tWarehouse );
        tAdjoint.set_solver_warehouse( &tWarehouse );
        tForward.set_dof_type_list( { MSI::Dof_Type::TEMP } );
        tAdjoint.set_dof_type_list( { MSI::Dof_Type::TEMP } );
        auto tGood        = std::make_shared< Failure_Algorithm >();
        auto tBad         = std::make_shared< Failure_Algorithm >();
        tBad->mFailOnCall = 1;
        tForward.set_nonlinear_algorithm( tGood, 0 );
        tAdjoint.set_nonlinear_algorithm( tBad, 0 );

        auto tParameters = prm::create_time_solver_algorithm_parameter_list();
        tParameters.set( "TSA_Num_Time_Steps", 2 );
        tParameters.set( "TSA_Time_Frame", 2.0 );
        auto tMonolithic = std::make_shared< Monolithic_Time_Solver >( tParameters );
        tMonolithic->set_nonlinear_solver( &tForward );
        tMonolithic->set_nonlinear_solver_for_sensitivity_analysis( &tAdjoint );
        Time_Solver tSolver;
        tSolver.set_solver_warehouse( &tWarehouse );
        tSolver.set_time_solver_algorithm( tMonolithic );
        tSolver.set_dof_type_list( { MSI::Dof_Type::TEMP } );

        REQUIRE_NOTHROW( tSolver.solve() );
        CHECK_THROWS( tSolver.solve_sensitivity() );
        CHECK( tBad->mCalls == 1 );
        CHECK( !tAdjoint.has_completed() );
        CHECK( tInput.mGradients == 0 );
        CHECK( tInput.mCommits == 2 );
    }
}    // namespace moris::tsa
