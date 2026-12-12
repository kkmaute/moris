/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <catch.hpp>
#include <cmath>
#include <string>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "linalg_typedefs.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "fn_EXA_Test_Utilities.hpp"
#include "HDF5_Tools.hpp"

using namespace moris;

// The input library reads these globals after each case selects its material
// model and time discretization. Mesh, load and tolerances remain common.
extern "C" {
bool gDGNonlinear          = false;
uint gDGTimeSteps          = 6;
real gDGFinalTime          = 0.3;
real gDGBeamHeight         = 0.43;
real gDGDensity            = 1.0;
real gDGAmplitude          = 0.15;
bool gPrintReferenceValues = false;
}

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

//---------------------------------------------------------------

namespace
{
    const std::string tOutputFileName = "Time_DG_Cantilever_Sensitivity.exo";
    const std::string tHdf5FileName   = "Time_DG_Cantilever_Sensitivity.hdf5";

    // All material/time variants retain the same gradient tolerances.
    constexpr real tSensitivityRelativeTolerance = 0.01;
    constexpr real tSensitivityAbsoluteTolerance = 1e-7;
    constexpr real tVolumeRelativeTolerance      = 2e-4;
    constexpr real tZeroDerivativeTolerance      = 1e-9;

    void
    run_workflow( bool aNonlinear, uint aTimeSteps = 6 )
    {
        gDGNonlinear  = aNonlinear;
        gDGTimeSteps  = aTimeSteps;
        gDGFinalTime  = 0.3;
        gDGBeamHeight = 0.43;
        gDGDensity    = 1.0;
        gDGAmplitude  = 0.15;

        int argc = 2;

        char tString1[] = "";
        char tString2[] = MORIS_EXAMPLE_INPUT_Time_DG_Cantilever_Sensitivity;

        char* argv[ 2 ] = { tString1, tString2 };

        // Each rank removes its own output. Keep earlier results from satisfying
        // a failed workflow's field/sweep checks, including the rank-zero HDF5 file.
        exa::remove_test_outputs( { tOutputFileName, tHdf5FileName } );

        REQUIRE( fn_WRK_Workflow_Main_Interface( argc, argv ) == 0 );
    }

    //---------------------------------------------------------------

    void
    check_results()
    {
        // The sweep checker reads the rank-zero result. It performs no collective
        // operations; the workflow and output cleanup above involve every rank.
        if ( par_rank() != 0 )
        {
            return;
        }

        hid_t  tFileID = open_hdf5_file( tHdf5FileName );
        herr_t tStatus = 0;

        Matrix< DDRMat > tObjectiveAnalytical;
        Matrix< DDRMat > tVolumeAnalytical;

        load_matrix_from_hdf5_file( tFileID, "objective_gradients eval_1-1 analytical", tObjectiveAnalytical, tStatus );
        REQUIRE( tStatus == 0 );

        load_matrix_from_hdf5_file( tFileID, "constraint_gradients eval_1-1 analytical", tVolumeAnalytical, tStatus );
        REQUIRE( tStatus == 0 );

        REQUIRE( tObjectiveAnalytical.numel() == 2 );
        REQUIRE( tVolumeAnalytical.numel() == 2 );

        // GEN may reorder ADVs. Identify height by dVolume/dh=3 instead of
        // assuming a fixed index; density has no effect on reference volume.
        const uint tHeightADVIndex = std::abs( tVolumeAnalytical( 0 ) ) > std::abs( tVolumeAnalytical( 1 ) ) ? 0 : 1;
        CHECK( tVolumeAnalytical( tHeightADVIndex ) == Approx( 3.0 ).epsilon( tVolumeRelativeTolerance ) );
        CHECK( tVolumeAnalytical( 1 - tHeightADVIndex ) == Approx( 0.0 ).margin( tZeroDerivativeTolerance ) );

        for ( uint tADVIndex = 0; tADVIndex < 2; ++tADVIndex )
        {
            CHECK( std::isfinite( tObjectiveAnalytical( tADVIndex ) ) );
            CHECK( std::abs( tObjectiveAnalytical( tADVIndex ) ) > 1e-9 );

            if ( gPrintReferenceValues )
            {
                MORIS_LOG_INFO( "DG sensitivity ADV %u (%s): objective %.16e, volume %.16e",
                        tADVIndex,
                        tADVIndex == tHeightADVIndex ? "height" : "density",
                        tObjectiveAnalytical( tADVIndex ),
                        tVolumeAnalytical( tADVIndex ) );
            }
        }

        // SWEEP stores both perturbations for each finite-difference scheme.
        // Their dataset labels preserve the evaluation/epsilon numbering.
        const Vector< std::string > tFDTypes = { "fd_forward", "fd_backward", "fd_central" };

        for ( uint tEpsilonIndex = 1; tEpsilonIndex <= 2; ++tEpsilonIndex )
        {
            for ( uint tFDIndex = 0; tFDIndex < tFDTypes.size(); ++tFDIndex )
            {
                Matrix< DDRMat >  tObjectiveFD;
                const std::string tSuffix = " eval_1-1 epsilon_" + std::to_string( tEpsilonIndex ) + "-2" + " " + tFDTypes( tFDIndex );

                load_matrix_from_hdf5_file( tFileID, "objective_gradients" + tSuffix, tObjectiveFD, tStatus );
                REQUIRE( tStatus == 0 );
                REQUIRE( tObjectiveFD.numel() == 2 );

                for ( uint tADVIndex = 0; tADVIndex < 2; ++tADVIndex )
                {
                    CHECK( std::isfinite( tObjectiveFD( tADVIndex ) ) );
                    CHECK( tObjectiveAnalytical( tADVIndex ) == Approx( tObjectiveFD( tADVIndex ) ).epsilon( tSensitivityRelativeTolerance ).margin( tSensitivityAbsoluteTolerance ) );
                }
            }
        }

        close_hdf5_file( tFileID );
    }
}    // namespace

//---------------------------------------------------------------

// Transient linear cantilever under a smooth body-force pulse; compares the
// multislab adjoint against FD for level-set height and material density ADVs.
TEST_CASE( "Time DG linear cantilever sensitivities", "[DGSensitivityLinear]" )
{
    run_workflow( false );
    check_results();
}

//---------------------------------------------------------------

// The same geometry, pulse and tolerances with StVK elasticity; checks both
// geometric/material gradients and the velocity-history adjoint recurrence.
TEST_CASE( "Time DG nonlinear cantilever sensitivities", "[DGSensitivityNonlinear]" )
{
    run_workflow( true );
    check_results();
}

//---------------------------------------------------------------

// One linear DG slab starts from prescribed rest, so no preceding solved slab
// consumes an adjoint carry. Check geometric/material gradients against FD to
// retain the initial-state terms when the unused carry assembly is omitted.
TEST_CASE( "Time DG single-slab cantilever sensitivities", "[DGSensitivitySingleSlab]" )
{
    run_workflow( false, 1 );
    check_results();
}
