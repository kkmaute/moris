/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 */

#include "catch.hpp"
#include <memory>

#include "cl_Communication_Tools.hpp"
#include "cl_SOL_Dist_Vector.hpp"
#include "cl_SOL_Warehouse.hpp"
#include "cl_TSA_Solver_Interface_Proxy.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "cl_TSA_Time_Solver_Algorithm.hpp"

namespace moris::tsa
{
    namespace
    {
        class Sensitivity_Input : public TSA_Solver_Interface_Proxy
        {
          public:
            uint              mColumns  = 1;
            sol::Dist_Vector* mCurrent  = nullptr;
            sol::Dist_Vector* mPrevious = nullptr;
            sol::Dist_Vector* mCarry    = nullptr;

            // The probe does not use forward state; avoid retaining the base
            // fixture's borrowed forward-vector pointers across solver cleanup.
            void set_solution_vector( sol::Dist_Vector* ) override
            {
            }

            void set_solution_vector_prev_time_step( sol::Dist_Vector* ) override
            {
            }

            Matrix< DDSMat > get_my_local_global_map() override
            {
                return { { static_cast< sint >( par_rank() ) } };
            }

            Matrix< DDSMat > get_my_local_global_overlapping_map() override
            {
                Matrix< DDSMat > tIds( par_size(), 1 );
                for ( sint i = 0; i < par_size(); ++i )
                {
                    tIds( i ) = i;
                }
                return tIds;
            }

            uint get_num_my_dofs() override
            {
                return 1;
            }

            uint get_num_rhs() override
            {
                return mColumns;
            }

            Matrix< DDUMat > get_constrained_Ids() override
            {
                return {};
            }

            void set_adjoint_solution_vector( sol::Dist_Vector* aVector ) override
            {
                mCurrent = aVector;
            }

            void set_previous_adjoint_solution_vector( sol::Dist_Vector* aVector ) override
            {
                mPrevious = aVector;
            }

            void set_adjoint_time_coupling( sol::Dist_Vector* aVector ) override
            {
                mCarry = aVector;
            }
        };

        class Sensitivity_Probe : public Time_Solver_Algorithm
        {
            Sensitivity_Input& mInput;

          public:
            uint mCalls = 0;

            explicit Sensitivity_Probe( Sensitivity_Input& aInput )
                    : mInput( aInput )
            {
            }

            void solve( Vector< sol::Dist_Vector* >& aVectors,
                    sol::Dist_Vector&                aCarry ) override
            {
                REQUIRE( aVectors.size() == 2 );
                CHECK( mInput.mCurrent == aVectors( 0 ) );
                CHECK( mInput.mPrevious == aVectors( 1 ) );
                CHECK( mInput.mCarry == &aCarry );

                for ( auto* tVector : { aVectors( 0 ), aVectors( 1 ), &aCarry } )
                {
                    Matrix< DDRMat > tValues;
                    tVector->extract_copy( tValues );
                    REQUIRE( tValues.n_cols() == mInput.mColumns );
                    for ( uint j = 0; j < tValues.n_cols(); ++j )
                    {
                        for ( uint i = 0; i < tValues.n_rows(); ++i )
                        {
                            CHECK( tValues( i, j ) == 0.0 );
                        }
                    }

                    // The next call must clear all state from this invocation.
                    tVector->vec_put_scalar( 7.0 );
                }
                ++mCalls;
            }
        };

        void check_repeated_sensitivities( sol::MapType aBackend )
        {
            Sensitivity_Input  tInput;
            sol::SOL_Warehouse tWarehouse( &tInput );
            tWarehouse.set_tpl_type( aBackend );
            auto tProbe = std::make_shared< Sensitivity_Probe >( tInput );

            {
                Time_Solver tSolver;
                tSolver.set_solver_warehouse( &tWarehouse );
                tSolver.set_time_solver_algorithm( tProbe );
                tSolver.set_dof_type_list( { MSI::Dof_Type::TEMP } );
                tSolver.solve();

                for ( uint i = 0; i < 8; ++i )
                {
                    tInput.mColumns = i % 3 + 1;
                    tSolver.solve_sensitivity();
                }
                CHECK( tProbe->mCalls == 8 );

                tInput.mCurrent  = nullptr;
                tInput.mPrevious = nullptr;
                tInput.mCarry    = nullptr;
                tProbe->set_time_solver( nullptr );
            }
        }
    }    // namespace

    // Exercise repeated calls on one owning solver, with ghost rows and changing
    // objective counts. Valgrind checks that every replaced pair is released;
    // the probe checks reset state and the interface's borrowed references.
    TEST_CASE( "Repeated Epetra sensitivities release replaced vectors", "[TSA][SensitivityOwnership]" )
    {
        check_repeated_sensitivities( sol::MapType::Epetra );
    }

#ifdef MORIS_HAVE_PETSC
    // PETSc owns a separate process lifetime, including the warehouse's finalize.
    // Use the same state/reference checks for its full and distributed vectors.
    TEST_CASE( "Repeated PETSc sensitivities release replaced vectors", "[.][SensitivityOwnershipPETSc]" )
    {
        REQUIRE( PetscInitializeNoArguments() == 0 );
        check_repeated_sensitivities( sol::MapType::Petsc );
    }
#endif
}    // namespace moris::tsa
