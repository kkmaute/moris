/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <catch.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "cl_Communication_Tools.hpp"     // MRS/COM/src
#include "cl_MTK_Exodus_IO_Helper.hpp"    // MTK/src
#include "cl_Matrix.hpp"
#include "moris_typedefs.hpp"

using namespace moris;

//---------------------------------------------------------------

// flag to print reference values
bool gPrintReferenceValues = false;

// settings of the input
bool gHalfRingUseSeitz            = false;
real gHalfRingFrictionCoefficient = -1.0;
uint gHalfRingNumElements         = 52;
sint gHalfRingNumLoadSteps        = 15;

// number of processors in x- and y-direction
uint gHalfRingNumProcessorsX = 0;
uint gHalfRingNumProcessorsY = 0;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

namespace
{
    /**
     * Run the example. In parallel, the domain is split such that many contact points lie
     * on another processor than the facet they are mapped onto.
     *
     * @param aNumProcessorsX number of processors in x-direction for four or more processors;
     *                        a smaller number is only split in y-direction
     */
    void run_half_ring( bool aUseSeitz, real aFrictionCoefficient, sint aNumLoadSteps, uint aNumProcessorsX )
    {
        // configure the input library
        gHalfRingUseSeitz            = aUseSeitz;
        gHalfRingFrictionCoefficient = aFrictionCoefficient;
        gHalfRingNumElements         = 52;
        gHalfRingNumLoadSteps        = aNumLoadSteps;
        gHalfRingNumProcessorsX      = par_size() < 4 ? 1 : aNumProcessorsX;
        gHalfRingNumProcessorsY      = par_size() / gHalfRingNumProcessorsX;

        // Remove earlier output, so that it cannot satisfy the checks. In parallel, every rank writes its own file.
        std::string tOutput = "Elastic_Half_Ring.exo";
        if ( par_size() > 1 )
        {
            tOutput += "." + std::to_string( par_size() ) + "." + std::to_string( par_rank() );
        }
        std::remove( tOutput.c_str() );

        const std::string   tInput = MORIS_EXAMPLE_INPUT_Elastic_Half_Ring;
        std::vector< char > tLibrary( tInput.begin(), tInput.end() );
        tLibrary.push_back( '\0' );

        char  tName[]      = "";
        char *tArguments[] = { tName, tLibrary.data() };

        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, tArguments ) == 0 );
    }

    //---------------------------------------------------------------

    // Get a nodal value at the given position. Collective; every rank gets the value.
    real get_value( mtk::Exodus_IO_Helper &aExo, real aX, real aY, uint aFieldIndex )
    {
        const uint tLastStep = gHalfRingNumLoadSteps - 1;

        // several ranks can hold the node, but not every rank does
        real tMinimum = std::numeric_limits< real >::max();
        real tMaximum = std::numeric_limits< real >::lowest();
        for ( uint iNode = 0; iNode < static_cast< uint >( aExo.get_number_of_nodes() ); iNode++ )
        {
            const uint             tNodeId      = aExo.get_node_id( iNode );
            const Matrix< DDRMat > tCoordinates = aExo.get_nodal_coordinate( tNodeId );

            if ( std::abs( tCoordinates( 0 ) - aX ) < 1.0e-6 && std::abs( tCoordinates( 1 ) - aY ) < 1.0e-6 )
            {
                const real tValue = aExo.get_nodal_field_value( tNodeId, aFieldIndex, tLastStep );
                tMinimum          = std::min( tMinimum, tValue );
                tMaximum          = std::max( tMaximum, tValue );
            }
        }
        tMinimum = min_all( tMinimum );
        tMaximum = max_all( tMaximum );

        INFO( "node at ( " << aX << ", " << aY << " )" );
        REQUIRE( tMinimum <= tMaximum );
        CHECK( tMinimum == Approx( tMaximum ) );
        return tMaximum;
    }

    //---------------------------------------------------------------

    void check_values(
            const std::string         &aName,
            const std::vector< real > &aActual,
            const std::vector< real > &aReference,
            real                       aTolerance )
    {
        REQUIRE( aActual.size() == aReference.size() );

        for ( uint iValue = 0; iValue < aActual.size(); iValue++ )
        {
            INFO( aName << " " << iValue );

            if ( gPrintReferenceValues && par_rank() == 0 )
            {
                std::cout << "REFERENCE " << aName << " " << iValue << " "
                          << std::setprecision( 17 ) << aActual[ iValue ] << '\n';
            }

            CHECK( aActual[ iValue ] == Approx( aReference[ iValue ] ).epsilon( aTolerance ) );
        }
    }

    //---------------------------------------------------------------

    /**
     * Check the final load step against stored references.
     *
     * @param aDisplacements UY of the inner surface at the crown of the ring, followed
     *                       by UX and UY of the block at ( 20, -4.85 )
     * @param aStrainEnergies strain energies of the outer shell, inner shell and block
     * @param aTolerance     relative tolerance
     */
    void check_results(
            const std::vector< real > &aDisplacements,
            const std::vector< real > &aStrainEnergies,
            real                       aTolerance )
    {
        const uint tLastStep = gHalfRingNumLoadSteps - 1;

        mtk::Exodus_IO_Helper tExo( "Elastic_Half_Ring.exo", tLastStep, false, false );

        // mesh and time
        REQUIRE( tExo.get_number_of_dimensions() == 2 );
        if ( par_size() == 1 )
        {
            CHECK( tExo.get_number_of_nodes() == 3796 );
            CHECK( tExo.get_number_of_elements() == 1972 );
        }
        CHECK( tExo.get_time_value() == Approx( static_cast< real >( gHalfRingNumLoadSteps ) ).margin( 1.0e-12 ) );

        // The weakly imposed motion of the ring must match the prescribed one; the full
        // displacement of 70.5 is reached after 70 load steps.
        // VIS fields 0/1 are node ID/index; the displacements follow.
        const real tPrescribed = -70.5 * gHalfRingNumLoadSteps / 70.0;
        CHECK( get_value( tExo, 100.0, 100.5, 3 ) == Approx( tPrescribed ).epsilon( 1.0e-3 ) );

        // displacements away from the contact surfaces
        check_values( "displacement",
                { get_value( tExo, 0.0, 10.5, 5 ),
                        get_value( tExo, 20.0, -4.85, 6 ),
                        get_value( tExo, 20.0, -4.85, 7 ) },
                aDisplacements,
                aTolerance );

        // strain energies
        check_values( "strain energy",
                { tExo.get_global_variable( 0, tLastStep ),
                        tExo.get_global_variable( 1, tLastStep ),
                        tExo.get_global_variable( 2, tLastStep ) },
                aStrainEnergies,
                aTolerance );
    }
}    // namespace

//---------------------------------------------------------------

// All references were obtained on 2026-12-30 from serial Release runs without link-time
// optimization. For the first 15 load steps, a Debug build gives the same values to 13
// digits. The two frictionless formulations discretize the same contact problem, so their
// references differ only by the discretization error. The mesh is too coarse for a
// mesh-converged solution with friction; those references only detect changes.

// Finite-strain frictionless contact using Mlika's energy-based formulation. The half
// ring is pressed into the block in 15 load steps. Newton's method must converge in
// every step, although contact points switch on and off.
TEST_CASE( "Elastic_Half_Ring_Mlika_Frictionless", "[HalfRingMlikaFrictionless]" )
{
    run_half_ring( false, -1.0, 15, 1 );

    // UY of the crown, UX and UY of the block
    const std::vector< real > tDisplacements = { -2.748003140046e+00, 4.067822671229e-02, -1.804820583185e+00 };

    // strain energy of the outer shell, inner shell and block
    const std::vector< real > tStrainEnergies = { 7.761566710173e+02, 6.674583506636e+03, 1.246881239135e+03 };

    check_results( tDisplacements, tStrainEnergies, 1.0e-6 );
}

//---------------------------------------------------------------

// The same frictionless problem using Seitz's formulation.
TEST_CASE( "Elastic_Half_Ring_Seitz_Frictionless", "[HalfRingSeitzFrictionless]" )
{
    run_half_ring( true, -1.0, 15, 4 );

    // UY of the crown, UX and UY of the block
    const std::vector< real > tDisplacements = { -2.748064880412e+00, 4.000436945475e-02, -1.805103571191e+00 };

    // strain energy of the outer shell, inner shell and block
    const std::vector< real > tStrainEnergies = { 7.760983869197e+02, 6.674618821811e+03, 1.246847765316e+03 };

    check_results( tDisplacements, tStrainEnergies, 1.0e-6 );
}

//---------------------------------------------------------------

// Seitz's formulation with Coulomb friction. The slip increments depend on the
// displacements of the previous load step.
TEST_CASE( "Elastic_Half_Ring_Seitz_Friction", "[HalfRingSeitzFriction]" )
{
    run_half_ring( true, 0.5, 15, 2 );

    // UY of the crown, UX and UY of the block
    const std::vector< real > tDisplacements = { -2.885488543766e+00, -3.908966206220e-01, -1.878668486892e+00 };

    // strain energy of the outer shell, inner shell and block
    const std::vector< real > tStrainEnergies = { 7.807969042761e+02, 6.611494554513e+03, 1.459977674158e+03 };

    check_results( tDisplacements, tStrainEnergies, 1.0e-6 );
}

//---------------------------------------------------------------

// The following cases run the full load path of 70 load steps, on which the crown
// lifts off and moves up. They take a few minutes each; the leading dot in the tags
// hides them, so that they only run when selected explicitly.

TEST_CASE( "Elastic_Half_Ring_Full_Mlika_Frictionless", "[.HalfRingFullMlikaFrictionless]" )
{
    run_half_ring( false, -1.0, 70, 1 );

    // UY of the crown, UX and UY of the block
    const std::vector< real > tDisplacements = { 6.477839907544e+01, 5.249927725882e-02, 1.242678680452e-02 };

    // strain energy of the outer shell, inner shell and block
    const std::vector< real > tStrainEnergies = { 1.865323359262e+04, 1.362014529209e+05, 2.934078010094e+03 };

    check_results( tDisplacements, tStrainEnergies, 1.0e-5 );
}

//---------------------------------------------------------------

TEST_CASE( "Elastic_Half_Ring_Full_Seitz_Frictionless", "[.HalfRingFullSeitzFrictionless]" )
{
    run_half_ring( true, -1.0, 70, 1 );

    // UY of the crown, UX and UY of the block
    const std::vector< real > tDisplacements = { 6.478107990856e+01, 5.259544062169e-02, 1.240279646871e-02 };

    // strain energy of the outer shell, inner shell and block
    const std::vector< real > tStrainEnergies = { 1.865140857961e+04, 1.362036236589e+05, 2.930666502818e+03 };

    check_results( tDisplacements, tStrainEnergies, 1.0e-5 );
}

//---------------------------------------------------------------

TEST_CASE( "Elastic_Half_Ring_Full_Seitz_Friction", "[.HalfRingFullSeitzFriction]" )
{
    run_half_ring( true, 0.5, 70, 2 );

    // UY of the crown, UX and UY of the block
    const std::vector< real > tDisplacements = { 1.779072024185e+01, -1.936890344188e+00, 9.963314750610e-01 };

    // strain energy of the outer shell, inner shell and block
    const std::vector< real > tStrainEnergies = { 2.787771664527e+04, 1.672166757759e+05, 2.269803319041e+05 };

    check_results( tDisplacements, tStrainEnergies, 1.0e-5 );
}
