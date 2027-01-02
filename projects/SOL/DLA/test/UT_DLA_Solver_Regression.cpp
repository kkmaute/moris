/* Copyright (c) 2026 University of Colorado. Licensed under the MIT license. */

#include "catch.hpp"
#include <cstdio>
#include <dlfcn.h>
#include <memory>
#include <optional>
#include <string>

#include "HDF5_Tools.hpp"

#include "cl_DLA_Linear_Problem.hpp"
#include "cl_DLA_Linear_Solver.hpp"
#include "cl_DLA_Linear_Solver_Amesos.hpp"
#include "cl_SOL_Dist_Matrix.hpp"
#include "cl_DLA_Linear_Solver_Algorithm.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_SOL_Dist_Map.hpp"
#include "cl_SOL_Dist_Vector.hpp"
#include "cl_SOL_Matrix_Vector_Factory.hpp"
#include "cl_Solver_Interface_Proxy.hpp"
#include "cl_Vector_Epetra.hpp"
#include "fn_PRM_SOL_Parameters.hpp"

#ifdef MORIS_HAVE_PETSC
#include "cl_DLA_Linear_Solver_PETSc.hpp"
#include "cl_DLA_Preconditioner_PETSc.hpp"
#include "cl_MatrixPETSc.hpp"
#include "cl_Vector_PETSc_Multi.hpp"
#endif

namespace moris::dla
{
    namespace
    {
        class Regression_Input : public Solver_Interface_Proxy
        {
          public:
            uint             mColumns = 3;
            Matrix< DDUMat > mConstraints;

            uint get_num_rhs() override
            {
                return mColumns;
            }

            Matrix< DDUMat > get_constrained_Ids() override
            {
                return mConstraints;
            }
        };

        class Element_Graph_Input : public Regression_Input
        {
          public:
            bool mProvideCounts = false;

            void compute_sparsity_pattern() override
            {
                if ( mProvideCounts && par_rank() == 0 )
                {
                    mNonZeroDigonal    = { 2, 2 };
                    mNonZeroOffDigonal = { 0, 0 };
                }
            }

            uint get_num_equation_objects_on_set( uint ) override
            {
                return par_rank() == 0 ? 1 : 0;
            }

            void get_element_topology( const uint&, const uint&, Matrix< DDSMat >& aTopology ) override
            {
                aTopology = { { 11 }, { 29 } };
            }
        };

        // The fixture borrows its matrix/vector; their scoped owners outlive it.
        class Regression_Problem : public Linear_Problem
        {
          public:
            Regression_Problem( Solver_Interface* aInput, sol::Dist_Vector* aLHS, sol::Dist_Vector* aRHS = nullptr, sol::Dist_Matrix* aMatrix = nullptr )
                    : Linear_Problem( aInput )
            {
                mPointVectorLHS = aLHS;
                mFreeVectorLHS  = aLHS;
                mPointVectorRHS = aRHS;
                mMat            = aMatrix;
            }

            void get_solution( Matrix< DDRMat >& ) override
            {
                // Tests inspect the borrowed vectors directly.
            }

            sint solve_linear_system() override
            {
                return 0;
            }
        };

        class Status_Algorithm : public Linear_Solver_Algorithm
        {
            sint mStatus;

          public:
            uint                  mCalls        = 0;
            bool                  mFailRankZero = false;
            sint                  mLimitRank    = -1;    // rank that reports an iteration limit
            std::optional< real > mLhsUpdate;

            explicit Status_Algorithm( sint aStatus )
                    : Linear_Solver_Algorithm( prm::create_linear_algorithm_parameter_list_amesos() )
                    , mStatus( aStatus )
            {
            }

            sint solve_linear_system() override
            {
                ++mCalls;
                mReachedIterationLimit = mLimitRank == par_rank();
                return mFailRankZero && par_rank() != 0 ? 0 : mStatus;
            }

            sint solve_linear_system( Linear_Problem* aProblem, sint ) override
            {
                if ( mLhsUpdate )
                {
                    aProblem->get_free_solver_LHS()->vec_put_scalar( *mLhsUpdate );
                }
                return this->solve_linear_system();
            }
        };

        real reference_value( sint aId, uint aColumn )
        {
            return 0.01 * aId + 2.0 * ( aColumn + 1 );
        }
    }    // namespace

    // Exercise a successful fallback and exhausted fallback lists without relying
    // on numerical convergence. Replacing the primary must preserve later slots.
    TEST_CASE( "DLA fallback status and bounds", "[DLASolverRegression]" )
    {
        Regression_Input                    tInput;
        sol::Matrix_Vector_Factory          tFactory( sol::MapType::Epetra );
        Matrix< DDSMat >                    tIds = { { 2 * par_rank() }, { 2 * par_rank() + 1 } };
        std::unique_ptr< sol::Dist_Map >    tMap( tFactory.create_map( tIds ) );
        std::unique_ptr< sol::Dist_Vector > tLHS( tFactory.create_vector( &tInput, tMap.get(), 1 ) );
        Regression_Problem                  tProblem( &tInput, tLHS.get() );

        auto tParameters = prm::create_linear_solver_parameter_list();
        tParameters.set( "DLA_max_lin_solver_restarts", 1 );
        Linear_Solver tSolver( tParameters );
        auto          tPrimary  = std::make_shared< Status_Algorithm >( -3 );
        auto          tFallback = std::make_shared< Status_Algorithm >( 0 );
        tSolver.set_linear_algorithm( 0, std::make_shared< Status_Algorithm >( -1 ) );
        tSolver.set_linear_algorithm( 1, tFallback );
        tSolver.set_linear_algorithm( 0, tPrimary );
        tSolver.solver_linear_system( &tProblem, 1 );
        CHECK( tPrimary->mCalls == 1 );
        CHECK( tFallback->mCalls == 1 );
        CHECK( tSolver.get_last_solve_status() == 0 );

        // More requested restarts than configured algorithms must stop safely.
        auto tExhaustedParameters = prm::create_linear_solver_parameter_list();
        tExhaustedParameters.set( "DLA_max_lin_solver_restarts", 5 );
        Linear_Solver tExhausted( tExhaustedParameters );
        tExhausted.set_linear_algorithm( 0, tPrimary );
        CHECK_NOTHROW( tExhausted.solver_linear_system( &tProblem, 1 ) );
        CHECK( tExhausted.get_last_solve_status() == -3 );

        // Only rank zero reports the error; every rank must enter the fallback.
        tPrimary->mFailRankZero = true;
        tSolver.solver_linear_system( &tProblem, 1 );
        CHECK( tFallback->mCalls == 2 );
        CHECK( tSolver.get_last_solve_status() == 0 );
        tExhausted.solver_linear_system( &tProblem, 1 );
        CHECK( tExhausted.get_last_solve_status() != 0 );
        CHECK_FALSE( tExhausted.reached_iteration_limit() );

        // The limit on rank zero must be known on all ranks, including those without a failure.
        tPrimary->mLimitRank = 0;
        tExhausted.solver_linear_system( &tProblem, 1 );
        CHECK( tExhausted.get_last_solve_status() != 0 );
        CHECK( tExhausted.reached_iteration_limit() );

        // A fallback that converges clears the limit.
        tSolver.solver_linear_system( &tProblem, 1 );
        CHECK_FALSE( tSolver.reached_iteration_limit() );

        // All ranks fail, but only rank zero because of the limit.
        tPrimary->mFailRankZero = false;
        tExhausted.solver_linear_system( &tProblem, 1 );
        CHECK( tExhausted.reached_iteration_limit() == ( par_size() == 1 ) );

        // The final algorithm decides: its breakdown outweighs the limit of the primary one.
        tSolver.set_linear_algorithm( 1, std::make_shared< Status_Algorithm >( -5 ) );
        tSolver.solver_linear_system( &tProblem, 1 );
        CHECK( tSolver.get_last_solve_status() == -5 );
        CHECK_FALSE( tSolver.reached_iteration_limit() );
    }

    // Run the HDF5 fixture in its own process so its library state is
    // independent of the legacy SLEPc and direct-solver cases.
    TEST_CASE( "DLA writes the successful fallback update", "[.][DLAFallbackOutput]" )
    {
        Regression_Input                    tInput;
        sol::Matrix_Vector_Factory          tFactory( sol::MapType::Epetra );
        Matrix< DDSMat >                    tIds = { { 2 * par_rank() }, { 2 * par_rank() + 1 } };
        std::unique_ptr< sol::Dist_Map >    tMap( tFactory.create_map( tIds ) );
        std::unique_ptr< sol::Dist_Vector > tLHS( tFactory.create_vector( &tInput, tMap.get(), 1 ) );
        Regression_Problem                  tProblem( &tInput, tLHS.get() );

        auto tParameters = prm::create_linear_solver_parameter_list();
        tParameters.set( "DLA_max_lin_solver_restarts", 1 );
        Linear_Solver tSolver( tParameters );
        auto          tPrimary  = std::make_shared< Status_Algorithm >( -3 );
        auto          tFallback = std::make_shared< Status_Algorithm >( 0 );
        tPrimary->mLhsUpdate    = 3.0;
        tFallback->mLhsUpdate   = 5.0;
        tSolver.set_linear_algorithm( 0, tPrimary );
        tSolver.set_linear_algorithm( 1, tFallback );

        const std::string tDump = "dla_fallback_update_" + std::to_string( par_size() );
        tSolver.set_LHS_output_filename( tDump );
        tLHS->vec_put_scalar( 2.0 );
        tSolver.solver_linear_system( &tProblem, 1 );
        CHECK( tSolver.get_last_solve_status() == 0 );

        const std::string tPath   = tDump + ".hdf5";
        hid_t             tFile   = open_hdf5_file( tPath, true, true );
        herr_t            tStatus = 0;
        Matrix< DDRMat >  tInitial, tFinal;
        load_matrix_from_hdf5_file( tFile, "init_guess", tInitial, tStatus );
        load_matrix_from_hdf5_file( tFile, "update", tFinal, tStatus );
        close_hdf5_file( tFile );
        std::remove( make_path_parallel( tPath ).c_str() );
        CHECK( tInitial( 0 ) == Approx( 2.0 ) );
        CHECK( tFinal( 0 ) == Approx( 5.0 ) );
    }

    // An exactly singular block must return to the manager, release native state,
    // and permit fallback. Reusing the algorithm on an identity then checks recovery.
    TEST_CASE( "Amesos numerical failure permits fallback", "[DLASolverRegression]" )
    {
        Regression_Input tInput;
        tInput.mColumns = 1;
        sol::Matrix_Vector_Factory          tFactory( sol::MapType::Epetra );
        Matrix< DDSMat >                    tIds = { { 2 * par_rank() }, { 2 * par_rank() + 1 } };
        std::unique_ptr< sol::Dist_Map >    tMap( tFactory.create_map( tIds ) );
        std::unique_ptr< sol::Dist_Matrix > tMatrix( tFactory.create_matrix( tMap.get(), tMap.get() ) );
        std::unique_ptr< sol::Dist_Vector > tLHS( tFactory.create_vector( &tInput, tMap.get(), 1 ) );
        std::unique_ptr< sol::Dist_Vector > tRHS( tFactory.create_vector( &tInput, tMap.get(), 1 ) );
        Matrix< DDRMat >                    tSingular = { { 1.0, 1.0 }, { 1.0, 1.0 } };
        tMatrix->insert_values( tIds, tIds, tSingular );
        tMatrix->matrix_global_assembly();
        tRHS->vec_put_scalar( 1.0 );
        tLHS->vec_put_scalar( 0.0 );
        Regression_Problem tProblem( &tInput, tLHS.get(), tRHS.get(), tMatrix.get() );

        auto tAlgorithmParameters = prm::create_linear_algorithm_parameter_list_amesos();
        tAlgorithmParameters.set( "Solver_Type", "Amesos_Umfpack" );
        auto tAmesos     = std::make_shared< Linear_Solver_Amesos >( tAlgorithmParameters );
        auto tParameters = prm::create_linear_solver_parameter_list();
        tParameters.set( "DLA_max_lin_solver_restarts", 1 );
        Linear_Solver tSolver( tParameters );
        auto          tFallback = std::make_shared< Status_Algorithm >( 0 );
        tSolver.set_linear_algorithm( 0, tAmesos );
        tSolver.set_linear_algorithm( 1, tFallback );
        CHECK_NOTHROW( tSolver.solver_linear_system( &tProblem, 1 ) );
        CHECK( tFallback->mCalls == 1 );
        CHECK( tSolver.get_last_solve_status() == 0 );

        Matrix< DDRMat > tIdentity = { { 1.0, 0.0 }, { 0.0, 1.0 } };
        tMatrix->mat_put_scalar( 0.0 );
        tMatrix->sum_into_values( tIds, tIds, tIdentity );
        tMatrix->matrix_global_assembly();
        CHECK( tAmesos->solve_linear_system( &tProblem, 2 ) == 0 );
        Matrix< DDRMat > tSolution;
        tLHS->extract_copy( tSolution );
        CHECK( tSolution( 0 ) == Approx( 1.0 ) );
        CHECK( tSolution( 1 ) == Approx( 1.0 ) );
    }

    // Reordered ownership and compact point maps must preserve MORIS-ID routing,
    // both scale factors and every RHS column during an Epetra vector update.
    TEST_CASE( "Epetra vector update follows MORIS IDs", "[DLASolverRegression]" )
    {
        Regression_Input           tInput;
        sol::Matrix_Vector_Factory tFactory( sol::MapType::Epetra );
        Matrix< DDSMat >           tSourceIds( 2, 1 ), tTargetIds( 2, 1 );
        for ( sint i = 0; i < 2; ++i )
        {
            tSourceIds( i ) = 101 + 7 * ( 2 * par_rank() + i );
            tTargetIds( i ) = 101 + 7 * ( 2 * ( ( par_rank() + 1 ) % par_size() ) + 1 - i );
        }
        std::unique_ptr< sol::Dist_Map > tSourceMap( tFactory.create_map( tSourceIds ) );
        std::unique_ptr< sol::Dist_Map > tTargetMap( tFactory.create_map( tTargetIds ) );

        for ( bool tSourcePoint : { false, true } )
        {
            for ( bool tTargetPoint : { false, true } )
            {
                std::unique_ptr< sol::Dist_Vector > tSource( tFactory.create_vector( &tInput, tSourceMap.get(), 3, tSourcePoint ) );
                std::unique_ptr< sol::Dist_Vector > tTarget( tFactory.create_vector( &tInput, tTargetMap.get(), 3, tTargetPoint ) );
                double**                            tSourceValues;
                double**                            tTargetValues;
                REQUIRE( dynamic_cast< Vector_Epetra& >( *tSource ).get_epetra_vector()->ExtractView( &tSourceValues ) == 0 );
                REQUIRE( dynamic_cast< Vector_Epetra& >( *tTarget ).get_epetra_vector()->ExtractView( &tTargetValues ) == 0 );
                for ( uint c = 0; c < 3; ++c )
                {
                    for ( uint i = 0; i < 2; ++i )
                    {
                        tSourceValues[ c ][ i ] = reference_value( tSourceIds( i ), c );
                        tTargetValues[ c ][ i ] = reference_value( tTargetIds( i ), c );
                    }
                }

                tTarget->vec_plus_vec( 2.0, *tSource, 0.5 );
                Matrix< DDRMat > tActual;
                tTarget->extract_copy( tActual );
                for ( uint c = 0; c < 3; ++c )
                {
                    for ( uint i = 0; i < 2; ++i )
                    {
                        CHECK( tActual( i, c ) == Approx( 2.5 * reference_value( tTargetIds( i ), c ) ) );
                    }
                }
            }
        }
    }

    // Switch the source on one rank, first to an equivalent map and then to
    // a reordered map. Both updates must agree on the need for redistribution.
    TEST_CASE( "Epetra vector update handles mixed source maps", "[DLASolverRegression]" )
    {
        if ( par_size() != 2 )
        {
            return;
        }

        Regression_Input           tInput;
        sol::Matrix_Vector_Factory tFactory( sol::MapType::Epetra );
        const sint                 tFirstId      = 101 + 14 * par_rank();
        Matrix< DDSMat >           tIds          = { { tFirstId }, { tFirstId + 7 } };
        Matrix< DDSMat >           tReorderedIds = { { tFirstId + 7 }, { tFirstId } };

        std::unique_ptr< sol::Dist_Map >    tMap( tFactory.create_map( tIds ) );
        std::unique_ptr< sol::Dist_Map >    tEquivalentMap( tFactory.create_map( tIds ) );
        std::unique_ptr< sol::Dist_Map >    tReorderedMap( tFactory.create_map( tReorderedIds ) );
        std::unique_ptr< sol::Dist_Vector > tTarget( tFactory.create_vector( &tInput, tMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tShared( tFactory.create_vector( &tInput, tMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tEquivalent( tFactory.create_vector( &tInput, tEquivalentMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tReordered( tFactory.create_vector( &tInput, tReorderedMap.get(), 3 ) );

        for ( uint c = 0; c < 3; ++c )
        {
            for ( uint i = 0; i < 2; ++i )
            {
                const real tValue                = reference_value( tIds( i ), c );
                ( *tShared )( tIds( i ), c )     = tValue;
                ( *tEquivalent )( tIds( i ), c ) = 2.0 * tValue;
                ( *tReordered )( tIds( i ), c )  = 3.0 * tValue;
            }
        }

        // Keep the original map on rank 0 for both updates.
        tTarget->vec_put_scalar( 0.0 );
        tTarget->vec_plus_vec( 1.0, par_rank() == 0 ? *tShared : *tEquivalent, 0.0 );
        Matrix< DDRMat > tEquivalentResult;
        tTarget->extract_copy( tEquivalentResult );

        tTarget->vec_plus_vec( 2.0, par_rank() == 0 ? *tShared : *tReordered, 0.5 );
        Matrix< DDRMat > tReorderedResult;
        tTarget->extract_copy( tReorderedResult );

        const real tEquivalentScale = par_rank() == 0 ? 1.0 : 2.0;
        const real tReorderedScale  = par_rank() == 0 ? 2.5 : 7.0;
        for ( uint c = 0; c < 3; ++c )
        {
            for ( uint i = 0; i < 2; ++i )
            {
                const real tValue = reference_value( tIds( i ), c );
                CHECK( tEquivalentResult( i, c ) == Approx( tEquivalentScale * tValue ) );
                CHECK( tReorderedResult( i, c ) == Approx( tReorderedScale * tValue ) );
            }
        }
    }

    // Prime the distributed importer, then replace the source on only one
    // rank. The independently constructed maps have equivalent ownership.
    TEST_CASE( "Epetra collectively rebuilds a mixed-source importer", "[DLASolverRegression]" )
    {
        if ( par_size() != 2 )
        {
            return;
        }

        Regression_Input                    tInput;
        sol::Matrix_Vector_Factory          tFactory( sol::MapType::Epetra );
        Matrix< DDSMat >                    tSourceIds = { { par_rank() } };
        Matrix< DDSMat >                    tTargetIds = { { 1 - par_rank() } };
        std::unique_ptr< sol::Dist_Map >    tSourceMap( tFactory.create_map( tSourceIds ) );
        std::unique_ptr< sol::Dist_Map >    tReplacementMap( tFactory.create_map( tSourceIds ) );
        std::unique_ptr< sol::Dist_Map >    tTargetMap( tFactory.create_map( tTargetIds ) );
        std::unique_ptr< sol::Dist_Vector > tSource( tFactory.create_vector( &tInput, tSourceMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tReplacement( tFactory.create_vector( &tInput, tReplacementMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tTarget( tFactory.create_vector( &tInput, tTargetMap.get(), 3 ) );

        tSource->vec_put_scalar( 2.0 );
        tReplacement->vec_put_scalar( 3.0 );
        tTarget->import_local_to_global( *tSource );
        auto& tSelected = par_rank() == 0 ? *tReplacement : *tSource;
        tTarget->import_local_to_global( tSelected );

        // Check that the result came from the selected source, then verify
        // whole-vector scaling and explicit column-zero scaling on Epetra.
        tTarget->scale_vector( 2.0 );
        tTarget->scale_vector( 3.0, 0 );
        const real       tExpected = par_rank() == 0 ? 4.0 : 6.0;
        Matrix< DDRMat > tActual;
        tTarget->extract_copy( tActual );
        CHECK( tActual( 0, 0 ) == Approx( 3.0 * tExpected ) );
        CHECK( tActual( 0, 1 ) == Approx( tExpected ) );
        CHECK( tActual( 0, 2 ) == Approx( tExpected ) );
    }

#ifdef MORIS_HAVE_PETSC
    // Run separately under mpirun and expect PETSC_ERR_ARG_OUTOFRANGE.
    TEST_CASE( "PETSc aborts on an unknown assembly ID", "[.][PETScInvalidAssemblyId]" )
    {
        REQUIRE( PetscInitializeNoArguments() == 0 );
        Regression_Input                 tInput;
        sol::Matrix_Vector_Factory       tFactory( sol::MapType::Petsc );
        Matrix< DDSMat >                 tOwned = { { static_cast< sint >( par_rank() ) } };
        std::unique_ptr< sol::Dist_Map > tMap( tFactory.create_map( tOwned, tOwned ) );
        {
            Matrix_PETSc tMatrix( &tInput, tMap.get() );
            if ( par_rank() == 0 )
            {
                const Matrix< DDSMat > tUnknown = { { 10000001 } };
                const Matrix< DDRMat > tValue   = { { 1.0 } };
                tMatrix.insert_values( tUnknown, tUnknown, tValue );
            }
            tMatrix.matrix_global_assembly();
        }
        tMap.reset();
        CHECK( PetscFinalize() == 0 );
        FAIL( "The communicator must abort on an unknown assembly ID." );
    }

    // This hidden case owns one PETSc lifetime. It checks multicolumn values,
    // repeated/replaced-source imports, serial AIJ capacity, and failure status.
    TEST_CASE( "PETSc solver and vector contracts", "[.][PETScSolverRegression]" )
    {
        struct Session
        {
            Session()
            {
                REQUIRE( PetscInitializeNoArguments() == 0 );
            }
            ~Session()
            {
                PetscFinalize();
            }
        } tSession;

        // The size-only constructor must also accept small sequential matrices.
        if ( par_size() == 1 )
        {
            Matrix_PETSc tSmall( 2, 2 );

            // The size-only constructor stores restriction operators with
            // reversed dimensions. Their row support can exceed 16 entries.
            Matrix_PETSc     tTransfer( 32, 2 );
            Matrix< DDSMat > tRows = { { 0 }, { 1 } };
            Matrix< DDSMat > tColumns( 32, 1 );
            Matrix< DDRMat > tValues( 2, 32 );
            for ( sint j = 0; j < 32; ++j )
            {
                tColumns( j )   = j;
                tValues( 0, j ) = j + 1.0;
                tValues( 1, j ) = 2.0 * ( j + 1.0 );
            }
            tTransfer.insert_values( tRows, tColumns, tValues );
            tTransfer.matrix_global_assembly();

            MatInfo tInfo;
            REQUIRE( MatGetInfo( tTransfer.get_petsc_matrix(), MAT_GLOBAL_SUM, &tInfo ) == 0 );
            CHECK( tInfo.nz_used == 64 );

            const PetscInt tRow = 0, tColumn = 31;
            PetscScalar    tValue;
            REQUIRE( MatGetValues( tTransfer.get_petsc_matrix(), 1, &tRow, 1, &tColumn, &tValue ) == 0 );
            CHECK( tValue == Approx( 32.0 ) );
        }

        Regression_Input           tInput;
        sol::Matrix_Vector_Factory tFactory( sol::MapType::Petsc );

        // Legacy graph fallback must preserve nonsymmetric column-major values.
        // Ranks without owned rows participate in both graph-construction paths.
        for ( bool tProvideCounts : { false, true } )
        {
            Element_Graph_Input tGraphInput;
            tGraphInput.mProvideCounts = tProvideCounts;
            Matrix< DDSMat > tGraphIds = { { 11 }, { 29 } };
            Matrix< DDSMat > tGraphOwned( par_rank() == 0 ? 2 : 0, 1 );
            if ( par_rank() == 0 )
            {
                tGraphOwned = tGraphIds;
            }

            std::unique_ptr< sol::Dist_Map > tGraphMap( tFactory.create_map( tGraphOwned, tGraphIds ) );
            Matrix_PETSc                     tGraphMatrix( &tGraphInput, tGraphMap.get() );
            tGraphInput.build_graph( &tGraphMatrix, true );

            Matrix< DDRMat > tExpected = { { 2.0, 3.0 }, { 5.0, 7.0 } };
            if ( par_rank() == 0 )
            {
                tGraphMatrix.insert_values( tGraphIds, tGraphIds, tExpected );
            }
            tGraphMatrix.matrix_global_assembly();

            if ( par_rank() == 0 )
            {
                Matrix< DDRMat > tActual( 2, 2 );
                tGraphMatrix.get_matrix_values( tGraphIds, tActual );
                for ( uint j = 0; j < tExpected.n_cols(); ++j )
                {
                    for ( uint i = 0; i < tExpected.n_rows(); ++i )
                    {
                        CHECK( tActual( i, j ) == Approx( tExpected( i, j ) ) );
                    }
                }
            }
        }

        const sint       tRows       = 32;
        const sint       tGlobalRows = tRows * par_size();
        Matrix< DDSMat > tOwned( tRows, 1 ), tShared( tGlobalRows, 1 ), tReversed( tRows, 1 );
        for ( sint i = 0; i < tRows; ++i )
        {
            tOwned( i )    = 101 + 7 * ( tRows * par_rank() + i );
            tReversed( i ) = 101 + 7 * ( tRows * ( ( par_rank() + 1 ) % par_size() ) + tRows - i - 1 );
        }
        for ( sint i = 0; i < tGlobalRows; ++i )
        {
            tShared( i ) = 101 + 7 * ( tGlobalRows - i - 1 );
        }
        std::unique_ptr< sol::Dist_Map > tOwnedMap( tFactory.create_map( tOwned, tShared ) );
        std::unique_ptr< sol::Dist_Map > tTargetMap( tFactory.create_map( tReversed, tShared ) );
        std::unique_ptr< sol::Dist_Map > tFullMap( tFactory.create_full_map( tOwned, tShared ) );

        // Only rank zero supplies an unknown ID. Every constructor must
        // reject it on all ranks before any constraint exchange.
        if ( par_rank() == 0 )
        {
            tInput.mConstraints = { { 100u } };
        }
        CHECK_THROWS_WITH( MultiVector_PETSc( &tInput, tOwnedMap.get(), 3 ), Catch::Contains( "Unknown constrained MORIS DOF ID 100" ) );
        CHECK_THROWS_WITH( Matrix_PETSc( &tInput, tOwnedMap.get(), "is" ), Catch::Contains( "Unknown constrained MORIS DOF ID 100" ) );
        tInput.mConstraints.set_size( 0, 0 );

        // A new source gets a distinct native object ID. Cached imports must
        // continue to copy changed values and rebuild for replacement sources.
        for ( bool tFullSource : { false, true } )
        {
            for ( bool tFullTarget : { false, true } )
            {
                auto*                               tSourceMap      = tFullSource ? tFullMap.get() : tOwnedMap.get();
                auto*                               tDestinationMap = tFullTarget ? tFullMap.get() : tTargetMap.get();
                const auto&                         tSourceIds      = tFullSource ? tShared : tOwned;
                const auto&                         tDestinationIds = tFullTarget ? tShared : tReversed;
                std::unique_ptr< sol::Dist_Vector > tDestination( tFactory.create_vector( &tInput, tDestinationMap, 3 ) );
                std::unique_ptr< sol::Dist_Vector > tSource;
                for ( uint tGeneration = 0; tGeneration < 2; ++tGeneration )
                {
                    // Local full vectors can change on only one rank. Invalidate
                    // the collective scatter plan consistently on all ranks.
                    if ( !tSource || !tFullSource || par_rank() == 0 )
                    {
                        tSource.reset( tFactory.create_vector( &tInput, tSourceMap, 3 ) );
                    }
                    Mat tNative = dynamic_cast< MultiVector_PETSc& >( *tSource ).get_petsc_vector();
                    for ( uint c = 0; c < 3; ++c )
                    {
                        PetscScalar* tData;
                        REQUIRE( MatDenseGetColumn( tNative, c, &tData ) == 0 );
                        for ( uint i = 0; i < tSourceIds.numel(); ++i )
                        {
                            tData[ i ] = ( tGeneration + 1 ) * reference_value( tSourceIds( i ), c );
                        }
                        REQUIRE( MatDenseRestoreColumn( tNative, &tData ) == 0 );
                    }
                    for ( uint tRepeat = 0; tRepeat < 2; ++tRepeat )
                    {
                        tDestination->vec_put_scalar( 99.0 );
                        tDestination->import_local_to_global( *tSource );
                        Matrix< DDRMat > tActual;
                        tDestination->extract_copy( tActual );
                        for ( uint c = 0; c < 3; ++c )
                        {
                            for ( uint i = 0; i < tDestinationIds.numel(); ++i )
                            {
                                CHECK( tActual( i, c ) == Approx( ( tGeneration + 1 ) * reference_value( tDestinationIds( i ), c ) ) );
                            }
                        }
                    }
                }
            }
        }

        // All-self imports are no-ops. Mixed aliasing must be rejected on
        // every rank before any rank enters the collective scatter setup.
        std::unique_ptr< sol::Dist_Vector > tAliasTarget( tFactory.create_vector( &tInput, tFullMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tAliasSource( tFactory.create_vector( &tInput, tFullMap.get(), 3 ) );
        tAliasTarget->vec_put_scalar( 2.0 );
        tAliasSource->vec_put_scalar( 3.0 );
        tAliasTarget->import_local_to_global( *tAliasTarget );
        if ( par_size() > 1 )
        {
            auto& tMixedSource = par_rank() == 0 ? *tAliasTarget : *tAliasSource;
            CHECK_THROWS_WITH( tAliasTarget->import_local_to_global( tMixedSource ), Catch::Contains( "alias on only some ranks" ) );
        }
        Matrix< DDRMat > tAliasValues;
        tAliasTarget->extract_copy( tAliasValues );
        CHECK( tAliasValues( 0, 0 ) == Approx( 2.0 ) );
        tAliasTarget->import_local_to_global( *tAliasSource );
        tAliasTarget->extract_copy( tAliasValues );
        CHECK( tAliasValues( 0, 0 ) == Approx( 3.0 ) );

        // Staggered solves import a subset update into the complete state. Only
        // matching fields change; validated carry additions remain strict even
        // when the workspace previously cached a partial-import plan.
        Matrix< DDSMat > tSubsetOwned( tRows / 2, 1 ), tSubsetShared( tGlobalRows / 2, 1 );
        for ( sint i = 0; i < tRows / 2; ++i )
        {
            tSubsetOwned( i ) = tOwned( 2 * i );
        }
        for ( sint i = 0; i < tGlobalRows / 2; ++i )
        {
            tSubsetShared( i ) = 101 + 14 * i;
        }
        std::unique_ptr< sol::Dist_Map >    tSubsetMap( tFactory.create_map( tSubsetOwned, tSubsetShared ) );
        std::unique_ptr< sol::Dist_Vector > tSubsetSource( tFactory.create_vector( &tInput, tSubsetMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tPartialTarget( tFactory.create_vector( &tInput, tFullMap.get(), 3 ) );
        std::unique_ptr< sol::Dist_Vector > tWorkspace( tFactory.create_vector( &tInput, tFullMap.get(), 3 ) );
        tPartialTarget->vec_put_scalar( 99.0 );
        for ( uint tRepeat = 0; tRepeat < 2; ++tRepeat )
        {
            tSubsetSource->vec_put_scalar( 3.5 * ( tRepeat + 1 ) );
            tPartialTarget->import_local_to_global( *tSubsetSource );
            Matrix< DDRMat > tPartialValues;
            tPartialTarget->extract_copy( tPartialValues );
            for ( uint c = 0; c < 3; ++c )
            {
                for ( uint i = 0; i < tShared.numel(); ++i )
                {
                    const bool tInSubset = ( ( tShared( i ) - 101 ) / 7 ) % 2 == 0;
                    CHECK( tPartialValues( i, c ) == Approx( tInSubset ? 3.5 * ( tRepeat + 1 ) : 99.0 ) );
                }
            }
        }
        tWorkspace->import_local_to_global( *tSubsetSource );
        CHECK_THROWS( tPartialTarget->add_vector( *tSubsetSource, *tWorkspace ) );

        std::unique_ptr< sol::Dist_Vector > tValues( tFactory.create_vector( &tInput, tOwnedMap.get(), 3 ) );
        CHECK( tValues->get_num_vectors() == 3 );
        tValues->vec_put_scalar( 2.5 );
        tValues->scale_vector( 2.0 );
        tValues->scale_vector( 3.0, 0 );
        Matrix< DDRMat > tActual;
        tValues->extract_copy( tActual );
        for ( uint c = 0; c < 3; ++c )
        {
            for ( uint i = 0; i < tOwned.numel(); ++i )
            {
                CHECK( tActual( i, c ) == Approx( c == 0 ? 15.0 : 5.0 ) );
            }
        }

        Matrix_PETSc       tMatrix( &tInput, tOwnedMap.get() );
        Vector< moris_id > tDiagonal( tRows, 0 ), tOffDiagonal( tRows, 0 );
        for ( sint i = 0; i < tRows; ++i )
        {
            for ( sint j = 0; j < 16; ++j )
            {
                const sint tColumn = ( tRows * par_rank() + i + j ) % tGlobalRows;
                if ( tColumn / tRows == par_rank() )
                {
                    ++tDiagonal( i );
                }
                else
                {
                    ++tOffDiagonal( i );
                }
            }
        }
        tMatrix.build_graph( tDiagonal, tOffDiagonal );
        MatInfo tInfo;
        REQUIRE( MatGetInfo( tMatrix.get_petsc_matrix(), MAT_GLOBAL_SUM, &tInfo ) == 0 );
        CHECK( tInfo.nz_allocated >= 16 * tGlobalRows );

        // The first RHS requires several iterations; the second is an exact
        // one-step mode. Its success must not erase the first column's failure.
        tInput.mColumns = 2;
        std::unique_ptr< sol::Dist_Vector > tRHS( tFactory.create_vector( &tInput, tOwnedMap.get(), 2 ) );
        std::unique_ptr< sol::Dist_Vector > tLHS( tFactory.create_vector( &tInput, tOwnedMap.get(), 2 ) );
        for ( sint i = 0; i < tRows; ++i )
        {
            const PetscInt    tRow       = tRows * par_rank() + i;
            const PetscInt    tColumns[] = { tRow, ( tRow + 1 ) % tGlobalRows };
            const PetscScalar tEntries[] = { 3.0, -1.0 };
            REQUIRE( MatSetValues( tMatrix.get_petsc_matrix(), 1, &tRow, 2, tColumns, tEntries, INSERT_VALUES ) == 0 );
        }
        REQUIRE( MatAssemblyBegin( tMatrix.get_petsc_matrix(), MAT_FINAL_ASSEMBLY ) == 0 );
        REQUIRE( MatAssemblyEnd( tMatrix.get_petsc_matrix(), MAT_FINAL_ASSEMBLY ) == 0 );
        Mat tNativeRHS = dynamic_cast< MultiVector_PETSc& >( *tRHS ).get_petsc_vector();
        for ( uint c = 0; c < 2; ++c )
        {
            PetscScalar* tData;
            REQUIRE( MatDenseGetColumn( tNativeRHS, c, &tData ) == 0 );
            for ( sint i = 0; i < tRows; ++i )
            {
                tData[ i ] = c == 0 ? tRows * par_rank() + i + 1.0 : 1.0;
            }
            REQUIRE( MatDenseRestoreColumn( tNativeRHS, &tData ) == 0 );
        }
        tLHS->vec_put_scalar( 0.0 );
        Regression_Problem tProblem( &tInput, tLHS.get(), tRHS.get(), &tMatrix );
        auto               tParameters = prm::create_linear_algorithm_parameter_list_petsc();
        tParameters.set( "KSPMaxits", 1 );
        tParameters.set( "KSPTol", 1e-12 );
        auto tPCParameters = prm::create_preconditioner_parameter_list( sol::PreconditionerType::PETSC );
        tPCParameters.set( "PCType", "none" );
        Preconditioner_PETSc tPC( tPCParameters );
        auto                 tLimited = std::make_shared< Linear_Solver_PETSc >( tParameters );
        tLimited->set_preconditioner( &tPC );
        CHECK( tLimited->solve_linear_system( &tProblem, 1 ) == KSP_DIVERGED_ITS );
        CHECK( tLimited->reached_iteration_limit() );

        auto tFallbackParameters = prm::create_linear_algorithm_parameter_list_petsc();
        tFallbackParameters.set( "KSPMaxits", 200 );
        tFallbackParameters.set( "KSPTol", 1e-12 );
        auto tFallback = std::make_shared< Linear_Solver_PETSc >( tFallbackParameters );
        tFallback->set_preconditioner( &tPC );
        auto tManagerParameters = prm::create_linear_solver_parameter_list();
        tManagerParameters.set( "DLA_max_lin_solver_restarts", 1 );
        Linear_Solver tManager( tManagerParameters );
        tManager.set_linear_algorithm( 0, tLimited );
        tManager.set_linear_algorithm( 1, tFallback );
        tManager.solver_linear_system( &tProblem, 1 );
        CHECK( tManager.get_last_solve_status() == 0 );
        CHECK_FALSE( tFallback->reached_iteration_limit() );

        // Check the actual residual independently of solver return codes.
        Mat tNativeLHS = dynamic_cast< MultiVector_PETSc& >( *tLHS ).get_petsc_vector();
        for ( uint c = 0; c < 2; ++c )
        {
            Vec tX, tB, tResidual;
            REQUIRE( MatDenseGetColumnVecRead( tNativeLHS, c, &tX ) == 0 );
            REQUIRE( MatDenseGetColumnVecRead( tNativeRHS, c, &tB ) == 0 );
            REQUIRE( VecDuplicate( tB, &tResidual ) == 0 );
            REQUIRE( MatMult( tMatrix.get_petsc_matrix(), tX, tResidual ) == 0 );
            REQUIRE( VecAXPY( tResidual, -1.0, tB ) == 0 );
            PetscReal tNorm, tRHSNorm;
            REQUIRE( VecNorm( tResidual, NORM_2, &tNorm ) == 0 );
            REQUIRE( VecNorm( tB, NORM_2, &tRHSNorm ) == 0 );
            CHECK( tNorm / tRHSNorm < 1e-10 );
            REQUIRE( VecDestroy( &tResidual ) == 0 );
            REQUIRE( MatDenseRestoreColumnVecRead( tNativeLHS, c, &tX ) == 0 );
            REQUIRE( MatDenseRestoreColumnVecRead( tNativeRHS, c, &tB ) == 0 );
        }
    }
#endif

#ifdef MORIS_HAVE_OPENBLAS
    // Trilinos may link MKL for PARDISO. It must not replace the selected
    // library, which happens silently if MKL precedes it on the link line.
    TEST_CASE( "MKL for PARDISO does not replace the selected BLAS library", "[DLA],[BLAS]" )
    {
        for ( const char* tFunction : { "dgemm_", "dgemv_", "dgetrf_", "dsyev_" } )
        {
            // find the library that provides the function to the whole program
            void*   tAddress = dlsym( RTLD_DEFAULT, tFunction );
            Dl_info tInfo;

            INFO( tFunction );
            REQUIRE( tAddress != nullptr );
            REQUIRE( dladdr( tAddress, &tInfo ) != 0 );

            const std::string tLibrary = tInfo.dli_fname;

            INFO( tLibrary );
            CHECK( tLibrary.substr( tLibrary.find_last_of( '/' ) + 1 ).find( "mkl" ) == std::string::npos );
        }
    }
#endif
}    // namespace moris::dla
