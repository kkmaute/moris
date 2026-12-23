/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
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

// Fixed regression settings are supplied before the input library is loaded.
extern "C" {
uint gArchElementsX        = 12;
uint gArchElementsY        = 4;
uint gArchTimeSteps        = 80;
real gArchFinalTime        = 20.0;
real gArchPressure         = 2.0e-4;
bool gPrintReferenceValues = false;
}

int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

namespace
{
    const std::string tOutputFileName = "Shallow_Arch_Snap_Through.exo";
    constexpr real    tRise           = 0.04;

    //---------------------------------------------------------------

    void
    run_workflow( bool aSnapThrough, uint aRefinement = 0 )
    {
        gArchElementsX = aRefinement == 2 ? 24 : 12;
        gArchElementsY = aRefinement == 2 ? 8 : 4;
        gArchTimeSteps = aRefinement == 0 ? 80 : 160;
        gArchFinalTime = 20.0;
        gArchPressure  = aSnapThrough ? 2.0e-4 : 2.0e-5;

        int   argc       = 2;
        char  tString1[] = "";
        char  tString2[] = MORIS_EXAMPLE_INPUT_Shallow_Arch_Snap_Through;
        char* argv[ 2 ]  = { tString1, tString2 };

        // Dedicated CTest directories and output removal exclude stale results.
        exa::remove_test_outputs( { tOutputFileName, "Shallow_Arch_Response.csv" } );
        REQUIRE( fn_WRK_Workflow_Main_Interface( argc, argv ) == 0 );
    }

    //---------------------------------------------------------------

    /** @brief Check stored responses for the fixed regression configuration. */
    void
    check_reference_response( bool  aSnapThrough,
            const Matrix< DDRMat >& aGlobalHistory,
            const Matrix< DDRMat >& aCrownHistory,
            real                    aMaximumCrownDeflection,
            real                    aMaximumKineticEnergy )
    {
        // References: 12x4 Q2 background, dt=0.25, T=20, optimized Armadillo
        // runs on one and two ranks. Rows select low and snapping loads.
        // The temporal samples are tau=2.5,5,10,15,20; no reference solve is run.
        const Matrix< DDRMat > tCrownReferences = {
            { -2.7034248537540846e-03, -2.5243569334518533e-03, -2.6656739678845758e-03, -1.2395685813679910e-05, -2.3867635120370916e-03 },
            { -3.1339492219312419e-02, -9.1737599193372515e-02, -3.9221147560181222e-03, -7.0098322973417102e-02, -2.6155886709460473e-02 }
        };
        const Vector< uint > tSampleSteps = { 9, 19, 39, 59, 79 };
        const uint           tCase        = aSnapThrough ? 1 : 0;

        if ( par_rank() == 0 )
        {
            for ( uint tSample = 0; tSample < tSampleSteps.size(); ++tSample )
            {
                const uint tStep = tSampleSteps( tSample );
                CHECK( aCrownHistory( tStep ) == Approx( tCrownReferences( tCase, tSample ) ).epsilon( 2e-5 ).margin( 2e-8 ) );
                if ( gPrintReferenceValues )
                {
                    MORIS_LOG_INFO( "Arch reference sample tau %.16e, crown UY %.16e",
                            aGlobalHistory( tStep, 0 ),
                            aCrownHistory( tStep ) );
                }
            }
        }

        // Columns: peak crown drop, peak kinetic energy, final mean UY,
        // final kinetic energy and final strain energy. All IQIs are global.
        const Matrix< DDRMat > tResponseReferences = {
            { 3.5595917842750529e-03, 2.3733432761869817e-11, -1.2650885836341030e-03, 1.9373751632054943e-11, 5.2480792512410764e-11 },
            { 9.8638144581792528e-02, 1.2260827164422040e-08, -1.3771600964284092e-02, 3.9343416068582136e-09, 3.2413186176778159e-09 }
        };
        if ( par_rank() == 0 )
        {
            CHECK( aMaximumCrownDeflection == Approx( tResponseReferences( tCase, 0 ) ).epsilon( 2e-5 ).margin( 2e-8 ) );
        }

        CHECK( aMaximumKineticEnergy == Approx( tResponseReferences( tCase, 1 ) ).epsilon( 2e-5 ).margin( 1e-14 ) );
        CHECK( aGlobalHistory( 79, 1 ) == Approx( 5.675650069324516e-3 ).epsilon( 1e-10 ) );
        CHECK( aGlobalHistory( 79, 2 ) == Approx( tResponseReferences( tCase, 2 ) ).epsilon( 2e-5 ).margin( 2e-8 ) );
        CHECK( aGlobalHistory( 79, 3 ) == Approx( tResponseReferences( tCase, 3 ) ).epsilon( 2e-5 ).margin( 1e-14 ) );
        CHECK( aGlobalHistory( 79, 4 ) == Approx( tResponseReferences( tCase, 4 ) ).epsilon( 2e-5 ).margin( 1e-14 ) );
    }

    //---------------------------------------------------------------

    void
    check_results( bool aSnapThrough )
    {
        REQUIRE( ( par_size() == 1 || par_size() == 2 ) );
        uint             tCrownCount             = 0;
        real             tMaximumCrownDeflection = 0.0;
        real             tFinalCrownUY           = 0.0;
        real             tMaximumKineticEnergy   = 0.0;
        Matrix< DDRMat > tCrownHistory( gArchTimeSteps, 1, 0.0 );

        // Global and nodal data share the helper's loaded-time index. Read
        // globals first and close that reader before inspecting nodal histories.
        Matrix< DDRMat > tGlobalHistory( gArchTimeSteps, 5, 0.0 );
        {
            mtk::Exodus_IO_Helper tGlobalOutput( tOutputFileName, gArchTimeSteps - 1 );
            for ( uint tStep = 0; tStep < gArchTimeSteps; ++tStep )
            {
                const real tArea          = tGlobalOutput.get_global_variable( 0, tStep );
                const real tIntegralUY    = tGlobalOutput.get_global_variable( 1, tStep );
                const real tKineticEnergy = tGlobalOutput.get_global_variable( 2, tStep );
                const real tStrainEnergy  = tGlobalOutput.get_global_variable( 3, tStep );
                const real tTime          = tGlobalOutput.get_time_value();

                CHECK( tTime == Approx( gArchFinalTime * real( tStep + 1 ) / real( gArchTimeSteps ) ).margin( 1e-10 ) );
                REQUIRE( std::isfinite( tArea ) );
                REQUIRE( tArea > 0.0 );
                CHECK( tArea == Approx( 0.02 * std::asin( 0.28 ) ).epsilon( 3e-3 ) );
                CHECK( std::isfinite( tIntegralUY ) );
                CHECK( std::isfinite( tKineticEnergy ) );
                CHECK( std::isfinite( tStrainEnergy ) );
                CHECK( tKineticEnergy >= -1e-16 );
                CHECK( tStrainEnergy >= -1e-16 );
                tMaximumKineticEnergy = std::max( tMaximumKineticEnergy, tKineticEnergy );

                tGlobalHistory( tStep, 0 ) = tTime;
                tGlobalHistory( tStep, 1 ) = tArea;
                tGlobalHistory( tStep, 2 ) = tIntegralUY / tArea;
                tGlobalHistory( tStep, 3 ) = tKineticEnergy;
                tGlobalHistory( tStep, 4 ) = tStrainEnergy;
            }
        }

        {
            mtk::Exodus_IO_Helper tExodusIO( tOutputFileName, gArchTimeSteps - 1 );
            REQUIRE( tExodusIO.get_number_of_dimensions() == 2 );
            REQUIRE( tExodusIO.get_number_of_nodes() > 0 );
            REQUIRE( tExodusIO.get_number_of_elements() > 0 );
            CHECK( tExodusIO.get_time_value() == Approx( gArchFinalTime ).margin( 1e-10 ) );

            // Stored counts are local to each VIS file, including unused void
            // vertices; they are shared by both load cases on the fixed mesh.
            if ( gArchElementsX == 12 && gArchElementsY == 4 )
            {
                const Vector< uint > tNodes    = par_size() == 1 ? Vector< uint >{ 160 } : Vector< uint >{ 76, 89 };
                const Vector< uint > tElements = par_size() == 1 ? Vector< uint >{ 122 } : Vector< uint >{ 62, 60 };
                CHECK( uint( tExodusIO.get_number_of_nodes() ) == tNodes( par_rank() ) );
                CHECK( uint( tExodusIO.get_number_of_elements() ) == tElements( par_rank() ) );
            }

            // The crown lies on rank zero's x=0 symmetry boundary. Each rank
            // checks its own VIS fields; global IQIs are already MPI assembled.
            uint           tCrownNodeId = 0;
            bool           tHasCrown    = false;
            Vector< uint > tInteriorNodes;
            for ( uint tNode = 0; tNode < uint( tExodusIO.get_number_of_nodes() ); ++tNode )
            {
                const uint             tId          = uint( tExodusIO.get_node_id( tNode ) );
                const Matrix< DDRMat > tCoordinates = tExodusIO.get_nodal_coordinate( tId );
                CHECK( tCoordinates( 0 ) >= -1e-10 );
                CHECK( tCoordinates( 0 ) <= 0.30 + 1e-10 );
                CHECK( tCoordinates( 1 ) >= -0.023 - 1e-10 );
                CHECK( tCoordinates( 1 ) <= 0.062 + 1e-10 );

                // VIS retains unused void vertices. Check orientation only at
                // nodes strictly inside the material, away from cut boundaries.
                const real tRadius      = std::hypot( tCoordinates( 0 ), tCoordinates( 1 ) + 0.96 );
                const real tEndLevelSet = 0.96 * ( tCoordinates( 0 ) - 0.28 ) - 0.28 * tCoordinates( 1 );
                if ( tRadius > 0.992 && tRadius < 1.008 && tEndLevelSet < -1e-5 )
                {
                    tInteriorNodes.push_back( tNode );
                }

                if ( std::abs( tCoordinates( 0 ) ) < 1e-10 && std::abs( tCoordinates( 1 ) - 0.05 ) < 1e-8 )
                {
                    tCrownNodeId = tId;
                    tHasCrown    = true;
                    ++tCrownCount;
                    CHECK( tCoordinates( 0 ) == Approx( 0.0 ).margin( 1e-10 ) );
                    CHECK( tCoordinates( 1 ) == Approx( 0.05 ).margin( 1e-8 ) );
                }
            }

            CHECK( tInteriorNodes.size() > 0 );

            std::ofstream tHistory;
            if ( par_rank() == 0 )
            {
                CHECK( tHasCrown );
                tHistory.open( "Shallow_Arch_Response.csv" );
                CHECK( tHistory.good() );
                tHistory << "time,crown_uy,mean_uy,kinetic_energy,strain_energy\n";
                tHistory << std::setprecision( 16 );
            }

            for ( uint tStep = 0; tStep < gArchTimeSteps; ++tStep )
            {
                // VIS reserves fields zero and one for Node_Id and Node_Index.
                const Matrix< DDRMat > tUX   = tExodusIO.get_nodal_field_vector( 2, tStep );
                const Matrix< DDRMat > tUY   = tExodusIO.get_nodal_field_vector( 3, tStep );
                const Matrix< DDRMat > tDetF = tExodusIO.get_nodal_field_vector( 4, tStep );
                for ( uint tNode : tInteriorNodes )
                {
                    CHECK( std::isfinite( tUX( tNode ) ) );
                    CHECK( std::isfinite( tUY( tNode ) ) );
                    CHECK( std::isfinite( tDetF( tNode ) ) );
                    CHECK( tDetF( tNode ) > 0.0 );
                }

                if ( par_rank() == 0 && tHasCrown )
                {
                    const real tCrownUY = tExodusIO.get_nodal_field_value( tCrownNodeId, 3, tStep );
                    CHECK( std::isfinite( tCrownUY ) );
                    CHECK( std::abs( tExodusIO.get_nodal_field_value( tCrownNodeId, 2, tStep ) ) < 1e-5 );
                    tMaximumCrownDeflection = std::max( tMaximumCrownDeflection, -tCrownUY );
                    tFinalCrownUY           = tCrownUY;
                    tCrownHistory( tStep )  = tCrownUY;
                    tHistory << tGlobalHistory( tStep, 0 ) << ',' << tCrownUY << ',' << tGlobalHistory( tStep, 2 ) << ','
                             << tGlobalHistory( tStep, 3 ) << ',' << tGlobalHistory( tStep, 4 ) << '\n';
                }
            }

            if ( gPrintReferenceValues )
            {
                MORIS_LOG_INFO( "Arch rank %u, pressure %.16e: nodes %d, elements %d, crown final %.16e, maximum drop %.16e, peak KE %.16e",
                        par_rank(),
                        gArchPressure,
                        tExodusIO.get_number_of_nodes(),
                        tExodusIO.get_number_of_elements(),
                        tFinalCrownUY,
                        tMaximumCrownDeflection,
                        tMaximumKineticEnergy );
            }

            if ( par_rank() == 0 )
            {
                // Require an actual passage through the chord into an inverted
                // arch; the low-load control must stay above that chord.
                if ( aSnapThrough )
                {
                    CHECK( tMaximumCrownDeflection > 2.0 * tRise );
                }
                else
                {
                    CHECK( tMaximumCrownDeflection < tRise );
                }
                CHECK( tMaximumKineticEnergy > 0.0 );
            }
        }

        if ( gArchElementsX == 12 && gArchElementsY == 4 && gArchTimeSteps == 80 )
        {
            check_reference_response( aSnapThrough, tGlobalHistory, tCrownHistory, tMaximumCrownDeflection, tMaximumKineticEnergy );
        }

        // Close all Exodus readers before this collective or another checker.
        REQUIRE( sum_all( tCrownCount ) >= 1 );
    }
}    // namespace

// Low step load on the immersed, clamped circular arch. Checks bounded motion,
// finite fields, endpoint energy IQIs and geometry/time data without inversion.
TEST_CASE( "Shallow arch below snap-through load", "[ArchSubcritical]" )
{
    run_workflow( false );
    check_results( false );
}

// Larger step load on the same arch. Checks that transient inertia carries the
// crown through the chord into the inverted configuration without path following.
TEST_CASE( "Dynamic snap-through of an immersed shallow arch", "[ArchSnapThrough]" )
{
    run_workflow( true );
    check_results( true );
}

// Optional temporal study retains the physical model and mesh while halving dt.
// Uses trajectory and IQI checks; compare its CSV with the fixed regression run.
TEST_CASE( "Shallow arch time-step refinement study", "[.ArchTimeRefined]" )
{
    run_workflow( true, 1 );
    check_results( true );
}

// Optional joint refinement doubles both background resolutions and halves dt.
// It checks inversion and physical fields independently of coarse-mesh references.
TEST_CASE( "Shallow arch mesh refinement study", "[.ArchMeshRefined]" )
{
    run_workflow( true, 2 );
    check_results( true );
}
