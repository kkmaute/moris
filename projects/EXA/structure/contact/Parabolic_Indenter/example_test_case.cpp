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

#include "cl_Logger.hpp"                  // MRS/IOS/src
#include "cl_MTK_Exodus_IO_Helper.hpp"    // MTK/src
#include "cl_Communication_Tools.hpp"     // MRS/COM/src

#include "cl_Matrix.hpp"
#include "fn_norm.hpp"

using namespace moris;

//---------------------------------------------------------------

// flag to print reference values
bool gPrintReferenceValues = false;

// settings of the linear input
uint gInterpolationOrder = 1;
uint gCaseIndex          = 0;

// settings of the nonlinear input
bool gIndenterUseSeitz            = false;
real gIndenterFrictionCoefficient = -1.0;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

#ifdef MORIS_HAVE_ARBORX
namespace
{
    // Run the complete workflow for the given input library.
    void run_input( const std::string &aLibrary )
    {
        std::vector< char > tLibrary( aLibrary.begin(), aLibrary.end() );
        tLibrary.push_back( '\0' );

        char  tName[]      = "";
        char *tArguments[] = { tName, tLibrary.data() };

        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, tArguments ) == 0 );
    }

    //---------------------------------------------------------------

    void check_linear_results()
    {
        // the reference node is identified by its serial ID
        REQUIRE( par_size() == 1 );

        const std::string tOutput = "Parabolic_Indenter_Linear_Case_0.e-s.0000";
        const uint        tNodeId = 294;

        mtk::Exodus_IO_Helper tExo( tOutput, 0, false, false );

        const Matrix< DDRMat > tCoordinates = tExo.get_nodal_coordinate( tNodeId );

        // VIS fields 0/1 are node ID/index; the displacements follow.
        const Matrix< DDRMat > tDisplacement = {
            { tExo.get_nodal_field_value( tNodeId, 2, 0 ) },
            { tExo.get_nodal_field_value( tNodeId, 3, 0 ) }
        };

        if ( gPrintReferenceValues )
        {
            std::cout << std::setprecision( 17 ) << "LINEAR_REFERENCE "
                      << tDisplacement( 0 ) << " " << tDisplacement( 1 ) << '\n';
        }

        // mesh
        REQUIRE( tExo.get_number_of_dimensions() == 2 );
        REQUIRE( tExo.get_number_of_nodes() == 313 );
        REQUIRE( tExo.get_number_of_elements() == 192 );

        const Matrix< DDRMat > tReferenceCoordinates = { { 0.5 }, { 0.5025 } };
        CHECK( norm( tCoordinates - tReferenceCoordinates ) < 1.0e-5 * norm( tReferenceCoordinates ) );

        // time
        CHECK( tExo.get_time_value() == Approx( 10.0 ).epsilon( 1.0e-8 ) );

        // displacement of the reference node
        const Matrix< DDRMat > tReferenceDisplacement = { { -1.929788901590124e-05 }, { -2.458317452982498e-02 } };
        CHECK( norm( tDisplacement - tReferenceDisplacement ) < 1.0e-5 * norm( tReferenceDisplacement ) );
    }

    //---------------------------------------------------------------

    void run_nonlinear( bool aUseSeitz, real aFrictionCoefficient )
    {
        // configure the input library
        gIndenterUseSeitz            = aUseSeitz;
        gIndenterFrictionCoefficient = aFrictionCoefficient;

        // Remove earlier output, so that it cannot satisfy the checks. In parallel, every rank writes its own file.
        std::string tOutput = "Parabolic_Indenter_NonLinear.exo";
        if ( par_size() > 1 )
        {
            tOutput += "." + std::to_string( par_size() ) + "." + std::to_string( par_rank() );
        }
        std::remove( tOutput.c_str() );

        run_input( MORIS_EXAMPLE_INPUT_Parabolic_Indenter_NonLinear );
    }

    //---------------------------------------------------------------

    // Get a nodal value at the given position. Collective; every rank gets the value.
    real get_value( mtk::Exodus_IO_Helper &aExo, real aX, real aY, uint aFieldIndex, uint aTimeStep )
    {
        // several ranks can hold the node, but not every rank does
        real tMinimum = std::numeric_limits< real >::max();
        real tMaximum = std::numeric_limits< real >::lowest();
        for ( uint iNode = 0; iNode < static_cast< uint >( aExo.get_number_of_nodes() ); iNode++ )
        {
            const uint             tNodeId      = aExo.get_node_id( iNode );
            const Matrix< DDRMat > tCoordinates = aExo.get_nodal_coordinate( tNodeId );

            if ( std::abs( tCoordinates( 0 ) - aX ) < 1.0e-10 && std::abs( tCoordinates( 1 ) - aY ) < 1.0e-10 )
            {
                const real tValue = aExo.get_nodal_field_value( tNodeId, aFieldIndex, aTimeStep );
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

    void check_values( const std::string &aName, const std::vector< real > &aActual, const std::vector< real > &aReference )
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

            CHECK( aActual[ iValue ] == Approx( aReference[ iValue ] ).epsilon( 1.0e-6 ) );
        }
    }

    //---------------------------------------------------------------

    /**
     * Check the final load step against stored references.
     *
     * @param aDisplacements UX and UY of the top body at ( 0.1, 0.1 ), followed by UX
     *                       and UY of the bottom body at ( 0.1, -0.1 )
     * @param aGlobalValues  strain energy of the top and the bottom body, followed by
     *                       the integral of UX over the top body
     */
    void check_nonlinear_results(
            const std::vector< real > &aDisplacements,
            const std::vector< real > &aGlobalValues )
    {
        // three load steps of unit length
        const uint tLastStep = 2;

        mtk::Exodus_IO_Helper tExo( "Parabolic_Indenter_NonLinear.exo", tLastStep, false, false );

        // mesh and time
        REQUIRE( tExo.get_number_of_dimensions() == 2 );
        if ( par_size() == 1 )
        {
            CHECK( tExo.get_number_of_nodes() == 466 );
            CHECK( tExo.get_number_of_elements() == 198 );
        }
        CHECK( tExo.get_time_value() == Approx( 3.0 ).margin( 1.0e-12 ) );

        // The weakly imposed boundary motion must match the prescribed one.
        CHECK( get_value( tExo, 0.0, 0.5, 2, tLastStep ) == Approx( 0.02 ).epsilon( 1.0e-2 ) );
        CHECK( get_value( tExo, 0.0, 0.5, 3, tLastStep ) == Approx( -0.0175 ).epsilon( 1.0e-2 ) );

        // Displacements of nodes inside the bodies, away from the contact surfaces.
        // VIS fields 0/1 are node ID/index; the displacements follow.
        check_values( "displacement",
                { get_value( tExo, 0.1, 0.1, 2, tLastStep ),
                        get_value( tExo, 0.1, 0.1, 3, tLastStep ),
                        get_value( tExo, 0.1, -0.1, 4, tLastStep ),
                        get_value( tExo, 0.1, -0.1, 5, tLastStep ) },
                aDisplacements );

        // global values
        check_values( "global value",
                { tExo.get_global_variable( 0, tLastStep ),
                        tExo.get_global_variable( 1, tLastStep ),
                        tExo.get_global_variable( 2, tLastStep ) },
                aGlobalValues );
    }
}    // namespace

//---------------------------------------------------------------

// Small-strain frictionless contact of the parabolic top body with a flat bottom
// body in one load step. Checks the mesh, time and displacement of one node.
TEST_CASE( "Parabolic_Indenter_Linear", "[IndenterLinear]" )
{
    run_input( MORIS_EXAMPLE_INPUT_Parabolic_Indenter_Linear );
    check_linear_results();
}

//---------------------------------------------------------------

// The references of the nonlinear cases were obtained on 2026-12-29 from serial
// Release runs. The Seitz references were updated on 2026-12-30, when the contact
// search started to use the curved source geometry; an exhaustive search over all
// facets gives the same values.
//
// The two frictionless formulations discretize the same contact problem with different
// contact stabilization, so their references differ only by the discretization error.

// Finite-strain frictionless contact using Mlika's energy-based formulation. The
// top body is pressed down and moved sideways in three physical load steps.
TEST_CASE( "Parabolic_Indenter_NonLinear_Mlika_Frictionless", "[IndenterMlikaFrictionless]" )
{
    run_nonlinear( false, -1.0 );

    // UX and UY of the top node, UX and UY of the bottom node
    const std::vector< real > tDisplacements = { 1.899106662385e-02, -1.190608590865e-02, 1.092148132551e-03, 1.146355166424e-02 };

    // strain energy of the top and bottom body, integral of UX over the top body
    const std::vector< real > tGlobalValues = { 4.470077766855e-02, 4.039793729174e-02, 5.972580096273e-03 };

    check_nonlinear_results( tDisplacements, tGlobalValues );
}

//---------------------------------------------------------------

// The same frictionless problem using Seitz's formulation, which evaluates the
// kinematics of the previous load step even without friction.
TEST_CASE( "Parabolic_Indenter_NonLinear_Seitz_Frictionless", "[IndenterSeitzFrictionless]" )
{
    run_nonlinear( true, -1.0 );

    // UX and UY of the top node, UX and UY of the bottom node
    const std::vector< real > tDisplacements = { 2.096757041970e-02, -1.112030285829e-02, 5.525320993312e-04, 1.114997514423e-02 };

    // strain energy of the top and bottom body, integral of UX over the top body
    const std::vector< real > tGlobalValues = { 4.935864411389e-02, 4.496736930183e-02, 6.213875546975e-03 };

    check_nonlinear_results( tDisplacements, tGlobalValues );
}

//---------------------------------------------------------------

// Seitz's formulation with Coulomb friction. The slip increments depend on the
// displacements of the previous load step.
TEST_CASE( "Parabolic_Indenter_NonLinear_Seitz_Friction", "[IndenterSeitzFriction]" )
{
    run_nonlinear( true, 0.3 );

    // UX and UY of the top node, UX and UY of the bottom node
    const std::vector< real > tDisplacements = { 1.610644206270e-02, -1.262298341161e-02, 1.931407167094e-03, 1.134426797035e-02 };

    // strain energy of the top and bottom body, integral of UX over the top body
    const std::vector< real > tGlobalValues = { 5.450169389142e-02, 4.297261511592e-02, 5.609892263230e-03 };

    check_nonlinear_results( tDisplacements, tGlobalValues );
}
#endif
