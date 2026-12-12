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
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>

#include "catch.hpp"
#include "fn_EXA_Test_Utilities.hpp"
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"

using namespace moris;

// Driver-owned globals are set before loading the input library.
extern "C" {
uint gTossElementsX        = 12;
uint gTossElementsY        = 2;
uint gTossTimeSteps        = 240;
real gTossFinalTime        = 0.012;
bool gPrintReferenceValues = false;
}

int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

namespace
{
    const std::string tOutputFileName  = "Toss_Ruler.exo";
    const std::string tHistoryFileName = "Toss_Ruler_history.csv";
    constexpr real    tLength          = 0.3;
    constexpr real    tHeight          = 0.06;
    constexpr real    tThickness       = 0.002;
    constexpr real    tDensity         = 7800.0;
    constexpr real    tPulseDuration   = 0.004;
    constexpr real    tMass            = tDensity * tThickness * tLength * tHeight;

    // Field order follows VISParameterList. Global values are already assembled
    // over all ranks; only nodal tip and orientation checks need MPI reductions.
    enum Global_Field : uint
    {
        AREA,
        CENTER_X,
        CENTER_Y,
        MOMENTUM_X,
        MOMENTUM_Y,
        ANGULAR_MOMENTUM,
        KINETIC_ENERGY,
        STRAIN_ENERGY
    };

    struct Flight_Diagnostics
    {
        real mMomentumX       = 0.0;
        real mMomentumY       = 0.0;
        real mAngularMomentum = 0.0;
        real mKineticEnergy   = 0.0;
        real mStrainEnergy    = 0.0;
        real mCenterX         = 0.0;
        real mCenterY         = 0.0;
        real mMinDetF         = std::numeric_limits< real >::infinity();
    };

    //---------------------------------------------------------------

    void
    check_results( bool aFullFlight )
    {
        const real            tDT = gTossFinalTime / gTossTimeSteps;
        Flight_Diagnostics    tFinal, tReleased;
        real                  tPeakStrainEnergy = 0.0;
        std::array< real, 2 > tTip              = { { 0.0, 0.0 } };
        std::ofstream         tCSV;

        if ( par_rank() == 0 )
        {
            tCSV.open( tHistoryFileName, std::ios::trunc );
            REQUIRE( tCSV.good() );
            tCSV << std::setprecision( 16 )
                 << "time,cx,cy,px,py,angular_momentum,kinetic_energy,strain_energy,total_energy,min_det_f,tip_ux,tip_uy\n"
                 << "0,0.15,0,0,0,0,0,0,0,1,0,0\n";
        }

        // Read global and nodal histories in separate passes: Exodus_IO_Helper
        // shares a time index across independently cached field types. Close the
        // global reader before opening the nodal checker on the same file.
        Matrix< DDRMat > tGlobalHistory( gTossTimeSteps, 7 );
        {
            mtk::Exodus_IO_Helper              tGlobalOutput( tOutputFileName, 0 );
            const std::array< std::string, 8 > tGlobalFieldNames = {
                "FinalArea", "CenterX", "CenterY", "MomentumX", "MomentumY", "AngularMomentum", "KineticEnergy", "StrainEnergy"
            };
            for ( uint tFieldIndex = AREA; tFieldIndex <= STRAIN_ENERGY; ++tFieldIndex )
            {
                REQUIRE( std::string( tGlobalOutput.get_global_variable_name( tFieldIndex ) ) == tGlobalFieldNames[ tFieldIndex ] );
            }

            for ( uint tStep = 0; tStep < gTossTimeSteps; ++tStep )
            {
                for ( uint tFieldIndex = CENTER_X; tFieldIndex <= STRAIN_ENERGY; ++tFieldIndex )
                {
                    tGlobalHistory( tStep, tFieldIndex - CENTER_X ) =
                            tGlobalOutput.get_global_variable( tFieldIndex, tStep );
                }

                CHECK( tGlobalOutput.get_time_value() == Approx( ( tStep + 1 ) * tDT ).margin( 1e-12 ) );
            }
        }

        {
            mtk::Exodus_IO_Helper tNodalOutput( tOutputFileName, 0 );
            REQUIRE( tNodalOutput.get_number_of_dimensions() == 2 );
            if ( !aFullFlight )
            {
                // Local references for the fixed 12x2 Q2 case, shared across
                // constitutive diagnostics; each of two ranks owns six columns.
                REQUIRE( ( par_size() == 1 || par_size() == 2 ) );
                REQUIRE( tNodalOutput.get_number_of_nodes() == ( par_size() == 1 ? 125 : 65 ) );
                REQUIRE( tNodalOutput.get_number_of_elements() == ( par_size() == 1 ? 24 : 12 ) );
            }
            else
            {
                REQUIRE( tNodalOutput.get_number_of_nodes() > 0 );
                REQUIRE( tNodalOutput.get_number_of_elements() > 0 );
            }

            // Check the reference grid and locate the right-edge midpoint by
            // coordinates, without assuming contiguous Exodus node IDs.
            const uint tNodeCount = tNodalOutput.get_number_of_nodes();
            uint       tTipNodeId = 0;
            bool       tHasTip    = false;

            for ( uint tNodeIndex = 0; tNodeIndex < tNodeCount; ++tNodeIndex )
            {
                const uint             tNodeId      = tNodalOutput.get_node_id( tNodeIndex );
                const Matrix< DDRMat > tCoordinates = tNodalOutput.get_nodal_coordinate( tNodeId );
                const uint             tIndexX      = std::lround( tCoordinates( 0 ) * 2 * gTossElementsX / tLength );
                const uint             tIndexY      = std::lround( ( tCoordinates( 1 ) + 0.5 * tHeight ) * 2 * gTossElementsY / tHeight );

                REQUIRE( tIndexX <= 2 * gTossElementsX );
                REQUIRE( tIndexY <= 2 * gTossElementsY );
                REQUIRE( tCoordinates( 0 ) == Approx( tIndexX * tLength / ( 2 * gTossElementsX ) ).margin( 1e-12 ) );
                REQUIRE( tCoordinates( 1 ) == Approx( -0.5 * tHeight + tIndexY * tHeight / ( 2 * gTossElementsY ) ).margin( 1e-12 ) );

                if ( std::abs( tCoordinates( 0 ) - tLength ) < 1e-12 && std::abs( tCoordinates( 1 ) ) < 1e-12 )
                {
                    tTipNodeId = tNodeId;
                    tHasTip    = true;
                }
            }

            const uint tTipCount = sum_all( static_cast< uint >( tHasTip ) );
            REQUIRE( tTipCount > 0 );

            for ( uint tStep = 0; tStep < gTossTimeSteps; ++tStep )
            {
                // Read scalar global IQIs directly. Do not sum them across MPI
                // ranks again: VIS has already performed the global assembly.
                tFinal.mCenterX         = tGlobalHistory( tStep, CENTER_X - CENTER_X );
                tFinal.mCenterY         = tGlobalHistory( tStep, CENTER_Y - CENTER_X );
                tFinal.mMomentumX       = tGlobalHistory( tStep, MOMENTUM_X - CENTER_X );
                tFinal.mMomentumY       = tGlobalHistory( tStep, MOMENTUM_Y - CENTER_X );
                tFinal.mAngularMomentum = tGlobalHistory( tStep, ANGULAR_MOMENTUM - CENTER_X );
                tFinal.mKineticEnergy   = tGlobalHistory( tStep, KINETIC_ENERGY - CENTER_X );
                tFinal.mStrainEnergy    = tGlobalHistory( tStep, STRAIN_ENERGY - CENTER_X );

                const real tTime = ( tStep + 1 ) * tDT;

                CHECK( std::isfinite( tFinal.mCenterX ) );
                CHECK( std::isfinite( tFinal.mCenterY ) );
                CHECK( std::isfinite( tFinal.mMomentumX ) );
                CHECK( std::isfinite( tFinal.mMomentumY ) );
                CHECK( std::isfinite( tFinal.mAngularMomentum ) );
                CHECK( std::isfinite( tFinal.mKineticEnergy + tFinal.mStrainEnergy ) );

                tPeakStrainEnergy = std::max( tPeakStrainEnergy, tFinal.mStrainEnergy );

                // VIS fields 0 and 1 are Node_Id and Node_Index; DetF follows
                // UX, UY, IncomingUX and IncomingUY at nodal field index 6.
                real tLocalMinDetF = std::numeric_limits< real >::infinity();
                for ( uint tNodeIndex = 0; tNodeIndex < tNodeCount; ++tNodeIndex )
                {
                    const uint tNodeId = tNodalOutput.get_node_id( tNodeIndex );
                    for ( uint tFieldIndex = 2; tFieldIndex <= 6; ++tFieldIndex )
                    {
                        const real tValue = tNodalOutput.get_nodal_field_value( tNodeId, tFieldIndex, tStep );
                        CHECK( std::isfinite( tValue ) );
                        if ( tFieldIndex == 6 )
                        {
                            tLocalMinDetF = std::min( tLocalMinDetF, tValue );
                        }
                    }
                }
                tFinal.mMinDetF = min_all( tLocalMinDetF );
                CHECK( tFinal.mMinDetF > 0.0 );
                CHECK( tNodalOutput.get_time_value() == Approx( tTime ).margin( 1e-12 ) );

                // Collective participation is independent of tip-node ownership.
                for ( uint tComponentIndex = 0; tComponentIndex < 2; ++tComponentIndex )
                {
                    const real tLocalTip    = tHasTip ? tNodalOutput.get_nodal_field_value( tTipNodeId, 2 + tComponentIndex, tStep ) : 0.0;
                    tTip[ tComponentIndex ] = sum_all( tLocalTip ) / tTipCount;
                    CHECK( std::isfinite( tTip[ tComponentIndex ] ) );
                }
                if ( std::abs( tTime - tPulseDuration ) < 0.5 * tDT )
                {
                    tReleased = tFinal;
                }

                if ( par_rank() == 0 )
                {
                    tCSV << tTime << ',' << tFinal.mCenterX << ',' << tFinal.mCenterY << ','
                         << tFinal.mMomentumX << ',' << tFinal.mMomentumY << ',' << tFinal.mAngularMomentum << ','
                         << tFinal.mKineticEnergy << ',' << tFinal.mStrainEnergy << ',' << tFinal.mKineticEnergy + tFinal.mStrainEnergy << ','
                         << tFinal.mMinDetF << ',' << tTip[ 0 ] << ',' << tTip[ 1 ] << '\n';
                }
            }
            if ( gPrintReferenceValues )
            {
                MORIS_LOG_INFO( "Toss ruler rank %u: nodes=%d elements=%d, tip=(%.16e,%.16e), E=%.16e, P=(%.16e,%.16e), H=%.16e",
                        par_rank(),
                        tNodalOutput.get_number_of_nodes(),
                        tNodalOutput.get_number_of_elements(),
                        tTip[ 0 ],
                        tTip[ 1 ],
                        tFinal.mKineticEnergy + tFinal.mStrainEnergy,
                        tFinal.mMomentumX,
                        tFinal.mMomentumY,
                        tFinal.mAngularMomentum );
            }
        }

        // Close the history readers before checking the final-area endpoint IQI.
        {
            mtk::Exodus_IO_Helper tFinalOutput( tOutputFileName, gTossTimeSteps - 1 );
            CHECK( tFinalOutput.get_time_value() == Approx( gTossFinalTime ).margin( 1e-12 ) );
            CHECK( tFinalOutput.get_global_variable( AREA, gTossTimeSteps - 1 ) == Approx( tLength * tHeight ).epsilon( 1e-10 ) );
        }

        // Net force is 0.5*b*R(t) in +y. For a symmetric triangular pulse,
        // its impulse acts at Tpulse/2. These references are mesh-independent.
        const real tImpulse = 0.5 * tThickness * 0.5 * 4.0e4 * tPulseDuration;

        CHECK( tFinal.mMomentumX == Approx( 0.0 ).margin( 1e-7 ) );
        CHECK( tFinal.mMomentumY == Approx( tImpulse ).epsilon( 1e-5 ) );
        CHECK( tFinal.mCenterX == Approx( 0.5 * tLength ).margin( 1e-7 ) );
        CHECK( tFinal.mCenterY == Approx( tImpulse / tMass * ( gTossFinalTime - 0.5 * tPulseDuration ) ).epsilon( 1e-4 ).margin( 1e-8 ) );
        CHECK( tFinal.mMomentumY == Approx( tReleased.mMomentumY ).epsilon( 1e-7 ) );

        // Exact angular momentum/energy conservation is not assumed for this
        // dissipative DG scheme. Full histories report their drift and decay.
        CHECK( tFinal.mKineticEnergy > 0.0 );
        CHECK( tFinal.mStrainEnergy > 0.0 );
        CHECK( tFinal.mKineticEnergy + tFinal.mStrainEnergy <= ( tReleased.mKineticEnergy + tReleased.mStrainEnergy ) * ( 1.0 + 1e-5 ) );

        if ( !aFullFlight )
        {
            // References recorded from the verified one-rank 12x2 Q2 case,
            // dt=50 us and T=12 ms. Reuse them on two ranks; no reference solve
            // is run by the test. Tolerances allow roundoff in stiff free flight.
            CHECK( tTip[ 0 ] == Approx( -0.002021374514632963 ).epsilon( 1e-6 ).margin( 2e-9 ) );
            CHECK( tTip[ 1 ] == Approx( -0.02169343580232468 ).epsilon( 1e-6 ).margin( 2e-9 ) );
            CHECK( tFinal.mKineticEnergy + tFinal.mStrainEnergy == Approx( 0.3072041374185144 ).epsilon( 1e-6 ) );
            CHECK( tFinal.mAngularMomentum == Approx( -0.02399696451822027 ).epsilon( 1e-6 ) );

            // The peak occurs during loading (2.05 ms). Check strain energy
            // separately so kinetic energy cannot mask a missing thickness or
            // accidental integration over time. Reference: the same saved
            // one-rank run, independently integrated with 5x5 spatial quadrature.
            CHECK( tPeakStrainEnergy == Approx( 6.432183785849486e-05 ).epsilon( 1e-5 ).margin( 1e-10 ) );
        }
        CHECK( std::abs( tTip[ 1 ] ) > ( aFullFlight ? 0.01 : 0.001 ) );
    }

    //---------------------------------------------------------------

    void
    run_workflow( bool aFullFlight )
    {
        gTossElementsX = aFullFlight ? 30 : 12;
        gTossElementsY = aFullFlight ? 4 : 2;
        gTossTimeSteps = aFullFlight ? 800 : 240;
        gTossFinalTime = aFullFlight ? 0.04 : 0.012;

        int argc = 2;

        char tString1[] = "";
        char tString2[] = MORIS_EXAMPLE_INPUT_Toss_Ruler;

        char* argv[ 2 ] = { tString1, tString2 };

        exa::remove_test_outputs( { tOutputFileName } );

        // The CSV is written only by rank zero and has no MPI filename suffix.
        if ( par_rank() == 0 )
        {
            std::remove( tHistoryFileName.c_str() );
        }
        barrier();

        REQUIRE( fn_WRK_Workflow_Main_Interface( argc, argv ) == 0 );
        check_results( aFullFlight );
    }
}    // namespace

// Free plane-stress StVK beam: asymmetric 4 ms pulse and 8 ms of free flight.
// Checks nodal fields, IQI momentum/energy, center-of-mass motion and final area.
TEST_CASE( "Planar toss ruler: pulse and free flight", "[TossRuler]" )
{
    run_workflow( false );
}

// Finer spatial mesh, literature-sized time step and 40 ms duration. Explicitly
// selected demonstration case; writes every slab and the complete IQI history
// for studying finite rotations and time-discretization dissipation.
TEST_CASE( "Planar toss ruler: full flight", "[.TossRulerFull]" )
{
    run_workflow( true );
}
