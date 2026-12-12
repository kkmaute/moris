/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <cmath>
#include <string>

#include "catch.hpp"
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "linalg_typedefs.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"
#include "cl_Logger.hpp"
#include "fn_EXA_Test_Utilities.hpp"

using namespace moris;

// Select each material variant before the workflow loads the input library.
extern "C" {
bool gDGNonlinear          = false;
uint gDGTimeSteps          = 6;
real gDGFinalTime          = 0.3;
real gDGBeamHeight         = 0.43;
real gDGDensity            = 1.0;
real gDGAmplitude          = 0.025;
bool gPrintReferenceValues = false;
}

int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

namespace
{
    const std::string tOutputFileName = "Time_DG_Cantilever_Forward.exo";

    void
    run_workflow( bool aNonlinear )
    {
        gDGNonlinear  = aNonlinear;
        gDGTimeSteps  = 6;
        gDGFinalTime  = 0.3;
        gDGBeamHeight = 0.43;
        gDGDensity    = 1.0;
        gDGAmplitude  = 0.025;

        int argc = 2;

        char tString1[] = "";
        char tString2[] = MORIS_EXAMPLE_INPUT_Time_DG_Cantilever_Forward;

        char* argv[ 2 ] = { tString1, tString2 };

        // Remove each rank's output before execution so stale fields cannot
        // satisfy the checker after a failed workflow.
        exa::remove_test_outputs( { tOutputFileName } );

        REQUIRE( fn_WRK_Workflow_Main_Interface( argc, argv ) == 0 );
    }

    //---------------------------------------------------------------

    void
    check_results()
    {
        // Analytical references: u=(0,-a*x^2*t), v=(0,-a*x^2), beam
        // [0,3]x[0,h]. Q2 space and DG(1) time reproduce these polynomials.
        // Each rank checks its local VIS file; node/element counts are local.
        uint tTipCount = 0;

        {
            mtk::Exodus_IO_Helper tExodusIO( tOutputFileName, gDGTimeSteps - 1 );
            REQUIRE( tExodusIO.get_number_of_dimensions() == 2 );

            // Fixed 12x4 Q2 background, h=0.43: references from the verified
            // one- and two-rank runs, shared by both material models. Counts
            // are local to each Exodus file; VIS includes unused void nodes.
            REQUIRE( ( par_size() == 1 || par_size() == 2 ) );
            REQUIRE( tExodusIO.get_number_of_nodes() == ( par_size() == 1 ? 200 : 104 ) );
            REQUIRE( tExodusIO.get_number_of_elements() == ( par_size() == 1 ? 72 : 36 ) );
            REQUIRE( tExodusIO.get_time_value() == Approx( gDGFinalTime ).margin( 1e-12 ) );

            for ( uint tNodeIndex = 0; tNodeIndex < uint( tExodusIO.get_number_of_nodes() ); ++tNodeIndex )
            {
                const uint             tNodeId      = uint( tExodusIO.get_node_id( tNodeIndex ) );
                const Matrix< DDRMat > tCoordinates = tExodusIO.get_nodal_coordinate( tNodeId );
                REQUIRE( tCoordinates( 0 ) >= -1e-10 );
                REQUIRE( tCoordinates( 0 ) <= 3.0 + 1e-10 );
                REQUIRE( tCoordinates( 1 ) >= -1e-10 );

                // VIS retains the full cut-cluster vertex list, including
                // unused void vertices outside the active beam.
                if ( tCoordinates( 1 ) > gDGBeamHeight + 1e-10 )
                {
                    continue;
                }

                // VIS fields 0 and 1 are Node_Id and Node_Index.
                CHECK( tExodusIO.get_nodal_field_value( tNodeId, 2, gDGTimeSteps - 1 ) == Approx( 0.0 ).margin( 2e-7 ) );
                CHECK( tExodusIO.get_nodal_field_value( tNodeId, 3, gDGTimeSteps - 1 ) == Approx( -gDGAmplitude * tCoordinates( 0 ) * tCoordinates( 0 ) * gDGFinalTime ).epsilon( 2e-5 ).margin( 2e-7 ) );

                if ( std::abs( tCoordinates( 0 ) - 3.0 ) < 1e-10 && std::abs( tCoordinates( 1 ) ) < 1e-10 )
                {
                    ++tTipCount;
                }
            }

            if ( gPrintReferenceValues )
            {
                MORIS_LOG_INFO( "DG cantilever rank %u: local nodes %d, local elements %d, final time %.16e",
                        par_rank(),
                        tExodusIO.get_number_of_nodes(),
                        tExodusIO.get_number_of_elements(),
                        tExodusIO.get_time_value() );
            }

            // Global IQIs are already assembled over all ranks.
            CHECK( tExodusIO.get_global_variable( 0, gDGTimeSteps - 1 ) == Approx( -9.0 * gDGAmplitude * gDGFinalTime * gDGBeamHeight ).epsilon( 2e-5 ).margin( 2e-7 ) );
            CHECK( tExodusIO.get_global_variable( 1, gDGTimeSteps - 1 ) == Approx( 3.0 * gDGBeamHeight ).epsilon( 1e-8 ) );
        }

        // The Exodus reader is closed before collective checks or another reader.
        REQUIRE( sum_all( tTipCount ) >= 1 );
    }

}    // namespace

// Linear manufactured bending on a level-set-cut cantilever; checks analytical
// nodal displacement, final integral displacement, volume, and mesh/time data.
TEST_CASE( "Time DG linear elastic cantilever", "[DGForwardLinear]" )
{
    run_workflow( false );
    check_results();
}

// Finite-deformation StVK cantilever with exact det(F)=1 manufactured shear;
// exercises nonlinear consistent tangents and temporal endpoint force assembly.
TEST_CASE( "Time DG nonlinear elastic cantilever", "[DGForwardNonlinear]" )
{
    run_workflow( true );
    check_results();
}
