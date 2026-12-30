/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <catch.hpp>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "HDF5_Tools.hpp"
#include "cl_Communication_Tools.hpp"    // MRS/COM/src
#include "cl_Logger.hpp"                 // MRS/IOS/src
#include "cl_Matrix.hpp"

using namespace moris;

//---------------------------------------------------------------

// flag to print criteria and gradients
bool gPrintReferenceValues = false;

// contact settings of the input
bool gIndenterUseSeitz            = false;
real gIndenterFrictionCoefficient = -1.0;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

namespace
{
    // names used in the messages of failed checks, in the order of the input
    const std::vector< std::string > tDesignVariables = {
        "top center x",
        "top apex y",
        "top curvature",
        "bottom surface y",
        "top Young's modulus"
    };

    const std::vector< std::string > tConstraints = {
        "strain energy bottom",
        "volume top",
        "volume bottom",
        "final displacement top"
    };

    // The volumes do not depend on all design variables; the derivative of the top
    // volume with respect to its center vanishes because of symmetry.
    const std::vector< std::vector< bool > > tIsConstraintGradientZero = {
        { false, false, false, false, false },
        { true, false, false, true, true },
        { true, true, true, false, true },
        { false, false, false, false, false }
    };

    //---------------------------------------------------------------

    void run_sensitivity( bool aUseSeitz, real aFrictionCoefficient )
    {
        // contact is not implemented for parallel computations
        REQUIRE( par_size() == 1 );

        // configure the input library
        gIndenterUseSeitz            = aUseSeitz;
        gIndenterFrictionCoefficient = aFrictionCoefficient;

        // Remove earlier output, so that it cannot satisfy the checks.
        std::remove( "Parabolic_Indenter_Sensitivity.hdf5" );

        // run the workflow
        const std::string   tInput = MORIS_EXAMPLE_INPUT_Parabolic_Indenter_Sensitivity;
        std::vector< char > tLibrary( tInput.begin(), tInput.end() );
        tLibrary.push_back( '\0' );

        char  tName[]      = "";
        char *tArguments[] = { tName, tLibrary.data() };

        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, tArguments ) == 0 );
    }

    //---------------------------------------------------------------

    Matrix< DDRMat > load_matrix( hid_t aFile, const std::string &aLabel )
    {
        herr_t           tStatus = 0;
        Matrix< DDRMat > tMatrix;

        load_matrix_from_hdf5_file( aFile, aLabel, tMatrix, tStatus );
        REQUIRE( tStatus == 0 );

        return tMatrix;
    }

    //---------------------------------------------------------------

    // Compare one adjoint derivative with the central finite difference.
    void check_derivative( real aAnalytical, real aFiniteDifference, bool aIsZero )
    {
        CHECK( std::isfinite( aAnalytical ) );

        if ( gPrintReferenceValues )
        {
            std::cout << std::setprecision( 12 ) << "GRADIENT " << aAnalytical << " " << aFiniteDifference << '\n';
        }

        if ( aIsZero )
        {
            CHECK( std::abs( aAnalytical ) < 1.0e-9 );
            CHECK( std::abs( aFiniteDifference ) < 1.0e-8 );
        }
        else
        {
            // Observed differences are below 2e-6. There is no absolute margin, as
            // the derivatives with respect to Young's modulus are small.
            CHECK( std::abs( aAnalytical ) > 0.0 );
            CHECK( aAnalytical == Approx( aFiniteDifference ).epsilon( 1.0e-5 ) );
        }
    }

    //---------------------------------------------------------------

    /**
     * Check the criteria at the nominal design and the sensitivities.
     *
     * @param aFinalDisplacement integral of UX over the top body in the final load
     *                           step; same reference as in the forward example
     */
    void check_sensitivities( real aFinalDisplacement )
    {
        const uint tNumADVs        = tDesignVariables.size();
        const uint tNumConstraints = tConstraints.size();

        // read the results of the sweep
        hid_t tFile = open_hdf5_file( "Parabolic_Indenter_Sensitivity.hdf5" );

        const Matrix< DDRMat > tConstraintValues = load_matrix( tFile, "constraints eval_1-1" );

        const Matrix< DDRMat > tObjectiveGradient   = load_matrix( tFile, "objective_gradients eval_1-1 analytical" );
        const Matrix< DDRMat > tObjectiveGradientFD = load_matrix( tFile, "objective_gradients eval_1-1 epsilon_1-1 fd_central" );

        const Matrix< DDRMat > tConstraintGradients   = load_matrix( tFile, "constraint_gradients eval_1-1 analytical" );
        const Matrix< DDRMat > tConstraintGradientsFD = load_matrix( tFile, "constraint_gradients eval_1-1 epsilon_1-1 fd_central" );

        REQUIRE( close_hdf5_file( tFile ) == 0 );

        // check sizes
        REQUIRE( tConstraintValues.numel() == tNumConstraints );
        REQUIRE( tObjectiveGradient.numel() == tNumADVs );
        REQUIRE( tObjectiveGradientFD.numel() == tNumADVs );
        REQUIRE( tConstraintGradients.n_rows() == tNumConstraints );
        REQUIRE( tConstraintGradients.n_cols() == tNumADVs );
        REQUIRE( tConstraintGradientsFD.n_rows() == tNumConstraints );
        REQUIRE( tConstraintGradientsFD.n_cols() == tNumADVs );

        if ( gPrintReferenceValues )
        {
            std::cout << std::setprecision( 17 ) << "FINAL_DISPLACEMENT " << tConstraintValues( 3 ) << '\n';
        }

        // The bottom block has width 1 and height 0.495. The volume is integrated
        // over three load steps of unit length.
        CHECK( tConstraintValues( 2 ) == Approx( 3.0 * 0.495 ).epsilon( 1.0e-10 ) );
        CHECK( tConstraintGradients( 2, 3 ) == Approx( 3.0 ).epsilon( 1.0e-8 ) );

        // The nominal design is the one of the forward example.
        CHECK( tConstraintValues( 3 ) == Approx( aFinalDisplacement ).epsilon( 1.0e-6 ) );

        // objective gradient
        for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
        {
            INFO( "strain energy top, " << tDesignVariables[ iADV ] );
            check_derivative( tObjectiveGradient( iADV ), tObjectiveGradientFD( iADV ), false );
        }

        // constraint gradients
        for ( uint iConstraint = 0; iConstraint < tNumConstraints; iConstraint++ )
        {
            for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
            {
                INFO( tConstraints[ iConstraint ] << ", " << tDesignVariables[ iADV ] );
                check_derivative(
                        tConstraintGradients( iConstraint, iADV ),
                        tConstraintGradientsFD( iConstraint, iADV ),
                        tIsConstraintGradientZero[ iConstraint ][ iADV ] );
            }
        }
    }
}    // namespace

//---------------------------------------------------------------

// All cases press the parabolic top body down and move it sideways in three load
// steps. They compare adjoint sensitivities with central finite differences of the
// complete workflow for the shapes of both bodies and Young's modulus of the top
// body. The final displacements are the references of the forward example in
// structure/contact/Parabolic_Indenter, which also documents their origin.

// Mlika's frictionless formulation does not depend on the previous load step.
TEST_CASE( "Parabolic_Indenter_Sensitivity_Mlika_Frictionless", "[IndenterSensitivityMlikaFrictionless]" )
{
    run_sensitivity( false, -1.0 );
    check_sensitivities( 5.972580096273e-03 );
}

//---------------------------------------------------------------

// Seitz's formulation evaluates the previous load step even without friction.
TEST_CASE( "Parabolic_Indenter_Sensitivity_Seitz_Frictionless", "[IndenterSensitivitySeitzFrictionless]" )
{
    run_sensitivity( true, -1.0 );
    check_sensitivities( 6.213875546975e-03 );
}

//---------------------------------------------------------------

// With friction, the backward solve must include the derivatives of the slip
// increments with respect to the displacements of the previous load step.
TEST_CASE( "Parabolic_Indenter_Sensitivity_Seitz_Friction", "[IndenterSensitivitySeitzFriction]" )
{
    run_sensitivity( true, 0.3 );
    check_sensitivities( 5.609892263230e-03 );
}
