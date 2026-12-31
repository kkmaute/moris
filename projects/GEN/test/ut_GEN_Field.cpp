/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Geometry.cpp
 *
 */

#include <cmath>
#include <memory>

#include "catch.hpp"
#include "paths.hpp"
#include "fn_trans.hpp"
#include "cl_GEN_User_Defined_Field.hpp"
#include "cl_GEN_Circle.hpp"
#include "cl_GEN_Constant_Field.hpp"
#include "cl_GEN_Line.hpp"
#include "cl_GEN_Plane.hpp"
#include "cl_GEN_Sphere.hpp"
#include "cl_GEN_Superellipse.hpp"
#include "cl_GEN_Superellipsoid.hpp"
#include "cl_GEN_Scaled_Field.hpp"
#include "cl_GEN_Level_Set_Geometry.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "fn_PRM_GEN_Parameters.hpp"

#include "cl_GEN_Geometry_Engine_Test.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "fn_check_equal.hpp"
#include "cl_MTK_Mesh_Factory.hpp"
#include "cl_MTK_Mesh_Pair.hpp"

#include "cl_SOL_Matrix_Vector_Factory.hpp"

namespace moris
{
    //------------------------------------------------------------------------------------------------------------------

    uint
    user_defined_phase_function( const gen::Geometry_Bitset& aGeometrySigns )
    {
        uint tPhaseIndex = 3;
        for ( uint tGeometryIndex = 0; tGeometryIndex < 8; tGeometryIndex++ )
        {
            if ( aGeometrySigns.test( tGeometryIndex ) )
            {
                tPhaseIndex = tGeometryIndex;
            }
        }

        return tPhaseIndex;
    }

    //------------------------------------------------------------------------------------------------------------------

    real
    user_defined_geometry_field(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aParameters )
    {
        return aCoordinates( 0 ) * pow( aParameters( 0 ), 2 ) + aCoordinates( 1 ) * pow( aParameters( 1 ), 3 );
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    user_defined_geometry_sensitivity(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aParameters,
            Matrix< DDRMat >&       aSensitivities )
    {
        aSensitivities = { { 2 * aCoordinates( 0 ) * aParameters( 0 ), 3 * aCoordinates( 1 ) * pow( aParameters( 1 ), 2 ) } };
    }


    //------------------------------------------------------------------------------------------------------------------

    void
    user_defined_geometry_spatial_gradient(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aParameters,
            Matrix< DDRMat >&       aSensitivities )
    {
        aSensitivities = { { pow( aParameters( 0 ), 2 ), pow( aParameters( 1 ), 3 ) } };
    }

    //------------------------------------------------------------------------------------------------------------------

}    // namespace moris

namespace moris::gen
{
    /**
     * Checks for an ellipse location in a swiss cheese (field array with circles or superellipses)
     *
     * @param aSwissCheese Level set geometry
     * @param aXCenter Field x center
     * @param aYCenter Field y center
     * @param aXSemidiameter Ellipse x semidiameter
     * @param aYSemidiameter Ellipse y semidiameter
     * @param aCheck Check if there is a hole (false checks to make sure there is no hole)
     */
    void check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            bool                                         aCheck = true );

    /**
     * Checks for an ellipse location in a swiss cheese (field array with spheres or superellipsoids)
     *
     * @param aSwissCheese Level set geometry
     * @param aXCenter Field x center
     * @param aYCenter Field y center
     * @param aZCenter Field z center
     * @param aXSemidiameter Ellipsoid x semidiameter
     * @param aYSemidiameter Ellipsoid y semidiameter
     * @param aZSemidiameter Ellipsoid z semidiameter
     * @param aCheck Check if there is a hole (false checks to make sure there is no hole)
     */
    void check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aZCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            real                                         aZSemidiameter,
            bool                                         aCheck = true );

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Phase Table", "[gen], [field], [phase table]" )
    {
        // Create phase table using number of geometries
        Phase_Table tPhaseTable( 3 );

        // Check number of phases
        CHECK( tPhaseTable.get_num_phases() == 8 );

        // Check individual phases
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 0 ) ) == 0 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 4 ) ) == 1 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 2 ) ) == 2 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 6 ) ) == 3 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 1 ) ) == 4 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 5 ) ) == 5 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 3 ) ) == 6 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 7 ) ) == 7 );

        // Create phase custom phase table
        Phase_Table tPhaseTableCustom( 3, Matrix< DDUMat >( { { 3, 2, 1, 0, 0, 1, 2, 3 } } ) );

        // Check number of phases
        CHECK( tPhaseTableCustom.get_num_phases() == 4 );

        // Check individual phases
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 0 ) ) == 3 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 4 ) ) == 2 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 2 ) ) == 1 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 6 ) ) == 0 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 1 ) ) == 0 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 5 ) ) == 1 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 3 ) ) == 2 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 7 ) ) == 3 );

        // Create phase custom phase table
        Phase_Table tPhaseTableFunction( &user_defined_phase_function, 4 );

        // Check number of phases
        CHECK( tPhaseTableFunction.get_num_phases() == 4 );

        // Check individual phases
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 0 ) ) == 3 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 4 ) ) == 2 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 2 ) ) == 1 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 6 ) ) == 2 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 1 ) ) == 0 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 5 ) ) == 2 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 3 ) ) == 1 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 7 ) ) == 2 );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Circle", "[gen], [field], [distributed advs], [circle]" )
    {
        // Design variable for x-component of circle centers, which will be shared.
        Design_Variable tCenterX( 0.0, 0.0, 0.0 );

        // Set up circle 1
        Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
        tFieldParameterLists.add_parameter_list( gen::Field_Type::CIRCLE );
        tFieldParameterLists.set( "center_x", tCenterX );
        tFieldParameterLists.set( "center_y", 1.0, 1.0, 1.0 );
        tFieldParameterLists.set( "radius", 1.0, 1.0, 1.0 );

        // Set up circle 2
        tFieldParameterLists.add_parameter_list( gen::Field_Type::CIRCLE );
        tFieldParameterLists.set( "center_x", tCenterX );
        tFieldParameterLists.set( "center_y", 2.0, 2.0, 2.0 );
        tFieldParameterLists.set( "radius", 2.0, 2.0, 2.0 );

        // Distributed ADVs
        sol::Matrix_Vector_Factory tDistributedFactory;

        Vector< sint >    tADVIds          = { 0, 1, 2, 3, 4 };
        sol::Dist_Map*    tADVMap          = tDistributedFactory.create_map( tADVIds );
        sol::Dist_Vector* tDistributedADVs = tDistributedFactory.create_vector( tADVMap, 1, false, true );

        // Define circles
        std::shared_ptr< Level_Set_Geometry > tCircle1;
        std::shared_ptr< Level_Set_Geometry > tCircle2;

        // Loop over ADV types
        for ( bool tDistributed : { false, true } )
        {
            // Create circles
            ADV_Manager    tADVManager;
            Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
            tCircle1 = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );
            tCircle2 = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 1 ) );

            // Set ADVs
            tDistributedADVs->replace_global_values( tADVIds, tADVManager.mADVs );

            // Set distributed ADVs
            if ( tDistributed )
            {
                tCircle1->set_advs( tDistributedADVs );
                tCircle2->set_advs( tDistributedADVs );
            }

            // Set coordinates for checking
            Matrix< DDRMat > tCoordinates0 = { { 0.0, 0.0 } };
            Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0 } };
            Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0 } };

            // Check field values
            CHECK( tCircle1->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates1 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 2.0 ) - 2.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates2 ) == Approx( sqrt( 5.0 ) - 1.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

            // Check sensitivity values
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -sqrt( 2.0 ) / 2.0, sqrt( 2.0 ) / 2.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), -1.0 / sqrt( 5.0 ), -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );

            // Change ADVs and coordinates
            tADVManager.mADVs = { 1.0, 1.0, 2.0, 2.0, 3.0 };
            tDistributedADVs->replace_global_values( tADVIds, tADVManager.mADVs );
            tCoordinates0( 0 ) = 1.0;
            tCoordinates0( 1 ) = -1.0;
            tCoordinates1( 0 ) = 3.0;
            tCoordinates1( 1 ) = 1.0;
            tCoordinates2( 0 ) = 4.0;
            tCoordinates2( 1 ) = 2.0;

            // Check field values
            CHECK( tCircle1->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates1 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 5.0 ) - 3.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates2 ) == Approx( sqrt( 10.0 ) - 2.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

            // Check sensitivity values
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), 1.0 / sqrt( 5.0 ), -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -3.0 / sqrt( 10.0 ), -1.0 / sqrt( 10.0 ), -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
        }

        // Clean up
        delete tDistributedADVs;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Superellipse", "[gen], [field], [superellipse]" )
    {
        // Set up field parameters
        Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
        tFieldParameterLists.add_parameter_list( gen::Field_Type::SUPERELLIPSE );
        tFieldParameterLists.set( "center_x", 3.0 );
        tFieldParameterLists.set( "center_y", 4.0 );
        tFieldParameterLists.set( "semidiameter_x", 1.0 );
        tFieldParameterLists.set( "semidiameter_y", 2.0 );
        tFieldParameterLists.set( "exponent", 2.0 );

        // Create superellipse
        ADV_Manager                           tADVManager;
        Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tSuperellipse = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 2.0, 2.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 3.0, 3.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 4.0, 4.0 } };

        // Check field values
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates0 ) == Approx( 0.414214 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates1 ) == Approx( -0.5 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        7.071067811865476e-01,
                        3.535533905932738e-01,
                        -7.071067811865476e-01,
                        -3.535533905932738e-01,    //
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        -0.000000000000000e+00,
                        5.000000000000000e-01,
                        -0.000000000000000e+00,
                        -2.500000000000000e-01,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        -1.000000000000000e+00,
                        0.000000000000000e+00,
                        -1.000000000000000e+00,
                        -0.000000000000000e+00,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        // Create new field parameters
        tFieldParameterLists = Submodule_Parameter_Lists( "GEOMETRIES" );
        tFieldParameterLists.add_parameter_list( gen::Field_Type::SUPERELLIPSE );
        tFieldParameterLists.set( "center_x", 2.0 );
        tFieldParameterLists.set( "center_y", 1.0 );
        tFieldParameterLists.set( "semidiameter_x", 4.0 );
        tFieldParameterLists.set( "semidiameter_y", 3.0 );
        tFieldParameterLists.set( "exponent", 4.0 );

        // Create new superellipse
        tADVManager    = ADV_Manager();
        tDesignFactory = Design_Factory( tFieldParameterLists, tADVManager );
        tSuperellipse  = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Change coordinates
        tCoordinates0 = { { -2.0, 1.0 } };
        tCoordinates1 = { { 0.0, 2.5 } };
        tCoordinates2 = { { 2.0, 5.0 } };

        // Check field values
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates1 ) == Approx( pow( 2.0, -0.75 ) - 1.0 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates2 ) == Approx( 1.0 / 3.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        0.25,
                        0.0,
                        -0.25,
                        0.0,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        pow( 2.0, 0.25 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 3.0,
                        -pow( 2.0, -0.75 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 6.0,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        -1.0 / 3.0,
                        0.0,
                        -4.0 / 9.0,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Superellipse Scaling", "[gen], [field], [superellipse]" )
    {
        // Use the same ellipse and reference points as the existing field test.
        // Construct through Design_Factory so the scaling parameter is exercised
        // through both PRM defaults and GEN field creation.
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SUPERELLIPSE ) );

        const Vector< std::string > tParameterNames = { "center_x", "center_y", "semidiameter_x", "semidiameter_y" };
        const Vector< real >        tParameters     = { 3.0, 4.0, 1.0, 2.0 };

        // Keep geometric parameters unlocked for the finite-difference perturbations.
        for ( uint iParameter = 0; iParameter < tParameters.size(); ++iParameter )
        {
            tFieldParameterLists( 0 ).set( tParameterNames( iParameter ), tParameters( iParameter ), false );
        }

        tFieldParameterLists( 0 ).set( "exponent", 2.0 );

        Vector< Matrix< DDRMat > > tCoordinates            = { { { 2.0, 2.0 } }, { { 3.0, 3.0 } }, { { 4.0, 4.0 } } };
        const Vector< real >       tReferenceValues        = { std::sqrt( 2.0 ) - 1.0, -0.5, 0.0 };
        const real                 tRootHalf               = 1.0 / std::sqrt( 2.0 );

        const Matrix< DDRMat >     tReferenceSensitivities = {
            { tRootHalf, 0.5 * tRootHalf, -tRootHalf, -0.5 * tRootHalf },
            { 0.0, 0.5, 0.0, -0.25 },
            { -1.0, 0.0, -1.0, 0.0 }
        };

        const real tStep = 1e-6;

        // Positive scaling preserves the zero contour, negative scaling reverses
        // its sign, and zero scaling must also zero all supported sensitivities.
        for ( real tScaling : { 0.0, 0.25, 2.5, -1.0 } )
        {
            INFO( "Scaling=" << tScaling );
            tFieldParameterLists( 0 ).set( "scaling", tScaling, false );

            ADV_Manager    tADVManager;
            Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );

            auto tSuperellipse = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

            REQUIRE( tSuperellipse != nullptr );

            for ( uint iPoint = 0; iPoint < tCoordinates.size(); ++iPoint )
            {
                CHECK( tSuperellipse->get_field_value( 0, tCoordinates( iPoint ) )
                        == Approx( tScaling * tReferenceValues( iPoint ) ).margin( 1e-12 ) );
                const Matrix< DDRMat > tSensitivities = tSuperellipse->get_dfield_dadvs( 0, tCoordinates( iPoint ) );

                REQUIRE( tSensitivities.numel() == 7 );

                for ( uint iParameter = 0; iParameter < tParameters.size(); ++iParameter )
                {
                    CHECK( tSensitivities( iParameter )
                            == Approx( tScaling * tReferenceSensitivities( iPoint, iParameter ) ).margin( 1e-12 ) );

                    // Perturb factory parameters independently of the analytical
                    // sensitivity implementation; scaling is a real parameter,
                    // so only the four supported geometric derivatives are checked.
                    tFieldParameterLists( 0 ).set( tParameterNames( iParameter ), tParameters( iParameter ) + tStep, false );

                    ADV_Manager    tPlusADVManager;
                    Design_Factory tPlusFactory( tFieldParameterLists, tPlusADVManager );
                    auto           tPlus      = std::dynamic_pointer_cast< Level_Set_Geometry >( tPlusFactory.get_geometries()( 0 ) );
                    const real     tPlusValue = tPlus->get_field_value( 0, tCoordinates( iPoint ) );

                    tFieldParameterLists( 0 ).set( tParameterNames( iParameter ), tParameters( iParameter ) - tStep, false );

                    ADV_Manager    tMinusADVManager;
                    Design_Factory tMinusFactory( tFieldParameterLists, tMinusADVManager );
                    auto           tMinus      = std::dynamic_pointer_cast< Level_Set_Geometry >( tMinusFactory.get_geometries()( 0 ) );
                    const real     tMinusValue = tMinus->get_field_value( 0, tCoordinates( iPoint ) );
                    tFieldParameterLists( 0 ).set( tParameterNames( iParameter ), tParameters( iParameter ), false );

                    CHECK( tSensitivities( iParameter ) == Approx( ( tPlusValue - tMinusValue ) / ( 2.0 * tStep ) ).margin( 1e-8 ) );
                }

                for ( uint iParameter = 4; iParameter < 7; ++iParameter )
                {
                    CHECK( tSensitivities( iParameter ) == MORIS_REAL_MAX );
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Sphere", "[gen], [field], [sphere]" )
    {
        // Set up geometry
        Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
        tFieldParameterLists.add_parameter_list( gen::Field_Type::SPHERE );
        tFieldParameterLists.set( "center_x", -1.0, -1.0, -1.0 );
        tFieldParameterLists.set( "center_y", 0.0, 0.0, 0.0 );
        tFieldParameterLists.set( "center_z", 1.0, 1.0, 1.0 );
        tFieldParameterLists.set( "radius", 2.0, 2.0, 2.0 );

        // Create sphere
        ADV_Manager                           tADVManager;
        Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tSphere = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 0.0, 0.0, 0.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0, 1.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0, 2.0 } };

        // Check field values
        CHECK( tSphere->get_field_value( 0, tCoordinates0 ) == Approx( sqrt( 2.0 ) - 2.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 5.0 ) - 2.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates2 ) == Approx( sqrt( 14.0 ) - 2.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { -sqrt( 2.0 ) / 2.0, 0.0, sqrt( 2.0 ) / 2.0, -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), -1.0 / sqrt( 5.0 ), 0.0, -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -3.0 / sqrt( 14.0 ), -sqrt( 2.0 / 7.0 ), -1.0 / sqrt( 14.0 ), -1.0 } } ), );

        // Change ADVs and coordinates
        tADVManager.mADVs = { { 0.0, 0.0, 1.0, 1.0 } };
        tCoordinates1     = { { 1.0, 1.0, -1.0 } };
        tCoordinates2     = { { 2.0, -2.0, 2.0 } };

        // Check field values
        CHECK( tSphere->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 6.0 ) - 1.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates2 ) == Approx( 2.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 0.0, 1.0, -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -1.0 / sqrt( 6.0 ), -1.0 / sqrt( 6.0 ), sqrt( 2.0 / 3.0 ), -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0, -1.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Superellipsoid", "[gen], [field], [superellipsoid]" )
    {
        // Set up field parameters
        Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
        tFieldParameterLists.add_parameter_list( gen::Field_Type::SUPERELLIPSOID );
        tFieldParameterLists.set( "center_x", 3.0 );
        tFieldParameterLists.set( "center_y", 4.0 );
        tFieldParameterLists.set( "center_z", 5.0 );
        tFieldParameterLists.set( "semidiameter_x", 1.0 );
        tFieldParameterLists.set( "semidiameter_y", 2.0 );
        tFieldParameterLists.set( "semidiameter_z", 4.0 );
        tFieldParameterLists.set( "exponent", 2.0 );

        // Create superellipsoid
        ADV_Manager                           tADVManager;
        Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tSuperellipsoid = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 2.0, 2.0, 5.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 3.0, 3.0, 5.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 4.0, 4.0, 5.0 } };

        // Check field values
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates0 ) == Approx( pow( 2.0, 1.0 / 2.0 ) - 1.0 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates1 ) == Approx( -0.5 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        sqrt( 2.0 ) / 2.0,
                        pow( 2.0, -3.0 / 2.0 ),
                        0.0,
                        -sqrt( 2.0 ) / 2.0,
                        -pow( 2.0, -3.0 / 2.0 ),
                        0.0,
                        -0.2450645353 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        0.5,
                        0.0,
                        0.0,
                        -0.25,
                        0.0,
                        0.0 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        -1.0,
                        0.0,
                        0.0,
                        -1.0,
                        0.0,
                        0.0,
                        0.0 } } ), );

        // Create new field parameters
        tFieldParameterLists = Submodule_Parameter_Lists( "GEOMETRIES" );
        tFieldParameterLists.add_parameter_list( gen::Field_Type::SUPERELLIPSOID );
        tFieldParameterLists.set( "center_x", 2.0 );
        tFieldParameterLists.set( "center_y", 1.0 );
        tFieldParameterLists.set( "center_z", 0.0 );
        tFieldParameterLists.set( "semidiameter_x", 5.0 );
        tFieldParameterLists.set( "semidiameter_y", 4.0 );
        tFieldParameterLists.set( "semidiameter_z", 3.0 );
        tFieldParameterLists.set( "exponent", 4.0 );

        // Create new superellipsoid
        tADVManager     = ADV_Manager();
        tDesignFactory  = Design_Factory( tFieldParameterLists, tADVManager );
        tSuperellipsoid = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Change coordinates
        tCoordinates0 = { { 2.0, -3.0, 0.0 } };
        tCoordinates1 = { { 2.0, -1.0, 1.5 } };
        tCoordinates2 = { { 2.0, 1.0, 4.0 } };

        // Check field values
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates1 ) == Approx( pow( 2.0, -0.75 ) - 1.0 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates2 ) == Approx( 1.0 / 3.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        0.25,
                        0.0,
                        0.0,
                        -0.25,
                        0.0,
                        0.0 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        pow( 2.0, 0.25 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 3.0,
                        0.0,
                        -pow( 2.0, -0.75 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 6.0,
                        -2.575923918612943e-02 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        0.0,
                        -1.0 / 3.0,
                        0.0,
                        0.0,
                        -4.0 / 9.0,
                        0.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Spatial derivatives of analytic fields", "[gen], [field], [spatial derivatives]" )
    {
        // Fields and the number of coordinates they depend on
        const Vector< std::pair< std::shared_ptr< gen::Field >, uint > > tFields = {
            { std::make_shared< gen::Constant_Field >( 0.7, "constant" ), 3 },
            { std::make_shared< gen::Line >( 0.1, -0.2, 0.6, 0.8, "line" ), 2 },
            { std::make_shared< gen::Circle >( 0.1, -0.2, 0.5, "circle" ), 2 },
            { std::make_shared< gen::Superellipse >( 0.1, -0.2, 0.5, 0.9, 4.0, 1.5, 0.01, "superellipse" ), 2 },
            { std::make_shared< gen::Plane >( 0.1, -0.2, 0.3, 0.48, 0.64, 0.6, "plane" ), 3 },
            { std::make_shared< gen::Sphere >( 0.1, -0.2, 0.3, 0.5, "sphere" ), 3 },
            { std::make_shared< gen::Superellipsoid >( 0.1, -0.2, 0.3, 0.5, 0.9, 0.7, 4.0, "superellipsoid" ), 3 }
        };

        const real             tStep        = 1.0e-6;
        const Matrix< DDRMat > tCoordinates = { { 0.75, 0.4, -0.35 } };

        for ( const auto& [ tField, tNumDims ] : tFields )
        {
            CAPTURE( tField->get_name() );

            Matrix< DDRMat > tDerivatives( 1, 3, 0.0 );
            tField->get_dfield_dcoordinates( 0, tCoordinates, tDerivatives );

            // Compare with central differences
            for ( uint iDim = 0; iDim < tNumDims; iDim++ )
            {
                CAPTURE( iDim );

                Matrix< DDRMat > tPerturbed = tCoordinates;
                tPerturbed( iDim ) += tStep;
                real tDifference = tField->get_field_value( 0, tPerturbed );
                tPerturbed( iDim ) -= 2.0 * tStep;
                tDifference -= tField->get_field_value( 0, tPerturbed );

                CHECK( tDerivatives( iDim ) == Approx( tDifference / ( 2.0 * tStep ) ).margin( 1.0e-8 ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "User-defined Geometry", "[gen], [field], [user-defined field]" )
    {
        // Create ADVs
        ADV_Manager   tADVManager( 2 );
        Vector< ADV > tADVs = {
            tADVManager.create_adv( { 0.5, 0.5, 0.5 } ),
            tADVManager.create_adv( { -1.0, -1.0, -1.0 } )
        };

        // Create user-defined field
        auto tUserDefinedField = std::make_shared< User_Defined_Field >(
                &user_defined_geometry_field,
                &user_defined_geometry_sensitivity,
                &user_defined_geometry_spatial_gradient,
                tADVs );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0 } };

        // Check field values
        CHECK( tUserDefinedField->get_field_value( tCoordinates1 ) == Approx( -0.75 ) );
        CHECK( tUserDefinedField->get_field_value( tCoordinates2 ) == Approx( -1.5 ) );

        // Check sensitivity values
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates1 ), Matrix< DDRMat >( { { 1.0, 3.0 } } ), );
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates2 ), Matrix< DDRMat >( { { 2.0, 6.0 } } ), );

        // Change ADVs and coordinates
        tADVManager.mADVs = { 0.5, 2.0 };
        tCoordinates1     = { { 0.0, 1.0 } };
        tCoordinates2     = { { 2.0, -1.0 } };
        tUserDefinedField->import_advs( nullptr );

        // Check field values
        CHECK( tUserDefinedField->get_field_value( tCoordinates1 ) == Approx( 8.0 ) );
        CHECK( tUserDefinedField->get_field_value( tCoordinates2 ) == Approx( -7.5 ) );

        // Check sensitivity values
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates1 ), Matrix< DDRMat >( { { 0.0, 12.0 } } ), );
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates2 ), Matrix< DDRMat >( { { 2.0, -12.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "B-spline Geometry", "[gen], [field], [distributed advs], [B-spline geometry]" )
    {
        // Set up 2 B-spline geometries
        Vector< real >                        tADVs;
        Matrix< DDRMat >                      tRadii = { { 0.5, 0.25 } };
        Vector< std::shared_ptr< Geometry > > tBSplineGeometries( 2 );

        // Loop over possible cases
        for ( uint tBSplineOrder = 1; tBSplineOrder < 3; tBSplineOrder++ )
        {
            for ( uint tLagrangeOrder = 1; tLagrangeOrder < 3; tLagrangeOrder++ )
            {
                for ( uint tRefinement = 0; tRefinement < 3; tRefinement++ )
                {
                    // Create circles
                    for ( uint tGeometryIndex = 0; tGeometryIndex < 2; tGeometryIndex++ )
                    {
                        Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
                        tFieldParameterLists.add_parameter_list( gen::Field_Type::CIRCLE );
                        tFieldParameterLists.set( "center_x", 0.0 );
                        tFieldParameterLists.set( "center_y", 0.0 );
                        tFieldParameterLists.set( "radius", tRadii( tGeometryIndex ) );
                        tFieldParameterLists.set( "discretization_mesh_index", 0 );
                        tFieldParameterLists.set( "discretization_lower_bound", -1.0 );
                        tFieldParameterLists.set( "discretization_upper_bound", 1.0 );

                        // Set up geometry
                        ADV_Manager    tADVManager;
                        Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
                        tBSplineGeometries( tGeometryIndex ) = tDesignFactory.get_geometries()( 0 );
                    }

                    // Create mesh
                    uint                     tNumElementsPerDimension = 10;
                    mtk::Interpolation_Mesh* tMesh                    = create_simple_mesh(
                            tNumElementsPerDimension,
                            tNumElementsPerDimension,
                            tLagrangeOrder,
                            tBSplineOrder,
                            tRefinement );

                    // Create geometry engine
                    Geometry_Engine_Parameters tGeometryEngineParameters;
                    tGeometryEngineParameters.mGeometries = tBSplineGeometries;
                    Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

                    // Get ADVs and upper/lower bounds
                    tADVs                       = tGeometryEngine.get_advs();
                    Vector< real > tLowerBounds = tGeometryEngine.get_lower_bounds();
                    Vector< real > tUpperBounds = tGeometryEngine.get_upper_bounds();

                    // Set epsilon for checking
                    real tEpsilon = std::numeric_limits< real >::epsilon() * 10;

                    // Check that ADVs were created and L2 was performed
                    if ( par_rank() == 0 )
                    {
                        uint tNumADVs = pow( tNumElementsPerDimension * pow( 2, tRefinement ) + tBSplineOrder, 2 ) * 2;
                        REQUIRE( tADVs.size() == tNumADVs );
                        REQUIRE( tLowerBounds.size() == tNumADVs );
                        REQUIRE( tUpperBounds.size() == tNumADVs );
                        for ( uint tBSplineIndex = 0; tBSplineIndex < tNumADVs; tBSplineIndex++ )
                        {
                            CHECK( tLowerBounds( tBSplineIndex ) == Approx( -1.0 ) );
                            CHECK( tUpperBounds( tBSplineIndex ) == Approx( 1.0 ) );
                        }
                    }
                    else
                    {
                        REQUIRE( tADVs.size() == 0 );
                        REQUIRE( tLowerBounds.size() == 0 );
                        REQUIRE( tUpperBounds.size() == 0 );
                    }

                    // Epsilon for field value checks must be larger for a quadratic Lagrange mesh
                    if ( tLagrangeOrder > 1 )
                    {
                        tEpsilon = 0.04;
                    }

                    // Quadratic Lagrange, quadratic B-spline is nearly impossible to check
                    if ( tLagrangeOrder < 2 and tBSplineOrder < 2 )
                    {
                        // Looop over both geometries
                        for ( uint tGeometryIndex = 0; tGeometryIndex < 2; tGeometryIndex++ )
                        {
                            // Get geometry back
                            std::shared_ptr< Level_Set_Geometry > tBSplineGeometry = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( tGeometryIndex ) );

                            // Get ID Offset
                            uint tOffset = tGeometryIndex * tMesh->get_max_entity_id( mtk::EntityRank::BSPLINE, 0 );

                            // Check field values and sensitivities at all nodes
                            Matrix< DDRMat > tTargetSensitivities;
                            for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
                            {
                                // Get node coordinates
                                Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

                                // Set approximate field target
                                Approx tApproxTarget =
                                        Approx( sqrt( pow( tNodeCoordinates( 0 ), 2 ) + pow( tNodeCoordinates( 1 ), 2 ) ) - tRadii( tGeometryIndex ) )
                                                .scale( 2.0 )
                                                .epsilon( tEpsilon );

                                // Check field value
                                CHECK( tBSplineGeometry->get_field_value( tNodeIndex, { {} } ) == tApproxTarget );

                                // Check sensitivities
                                if ( (uint)par_rank() == tMesh->get_entity_owner( tNodeIndex, mtk::EntityRank::NODE, 0 ) )
                                {
                                    Matrix< DDRMat > tMatrix = trans( tMesh->get_t_matrix_of_node_loc_ind( tNodeIndex, 0 ) );
                                    Matrix< DDSMat > tIDs    = trans( tMesh->get_coefficient_IDs_of_node( tNodeIndex, 0 ) );
                                    Vector< sint >   tIDVector( tIDs.length() );
                                    for ( uint iIndex = 0; iIndex < tIDVector.size(); iIndex++ )
                                    {
                                        tIDVector( iIndex ) = tIDs( iIndex ) + tOffset;
                                    }
                                    CHECK_EQUAL( tBSplineGeometry->get_dfield_dadvs( tNodeIndex, { {} } ), tMatrix, );
                                    CHECK_EQUAL( tBSplineGeometry->get_determining_adv_ids( tNodeIndex, { {} } ), tIDVector, );
                                }
                            }

                            // Set new ADVs
                            for ( uint iADVIndex = 0; iADVIndex < tADVs.size(); iADVIndex++ )
                            {
                                tADVs( iADVIndex ) = tADVs( iADVIndex ) + ( tRadii( tGeometryIndex ) / 2.0 );
                            }
                            tGeometryEngine.set_advs( tADVs );

                            // Check field values at all nodes again
                            for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
                            {
                                // Get node coordinates
                                Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

                                // Set approximate target
                                Approx tApproxTarget =
                                        Approx( sqrt( pow( tNodeCoordinates( 0 ), 2 ) + pow( tNodeCoordinates( 1 ), 2 ) ) - ( tRadii( tGeometryIndex ) / 2.0 ) )
                                                .scale( 2.0 )
                                                .epsilon( tEpsilon );

                                // Check field value
                                CHECK( tBSplineGeometry->get_field_value( tNodeIndex, { {} } ) == tApproxTarget );
                            }

                            // Reset ADVs for next geometry
                            for ( uint iADVIndex = 0; iADVIndex < tADVs.size(); iADVIndex++ )
                            {
                                tADVs( iADVIndex ) = tADVs( iADVIndex ) - ( tRadii( tGeometryIndex ) / 2.0 );
                            }
                            tGeometryEngine.set_advs( tADVs );
                        }

                        // Delete mesh pointer
                        delete tMesh;
                    }
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Stored Field", "[gen], [field], [stored field]" )
    {
        // Create mesh
        mtk::Interpolation_Mesh* tMesh = create_simple_mesh( 6, 6 );

        // Level set circle parameter list
        Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
        tFieldParameterLists.add_parameter_list( gen::Field_Type::CIRCLE );
        tFieldParameterLists.set( "center_x", 0.0, 0.0, 0.0 );
        tFieldParameterLists.set( "center_y", 0.0, 0.0, 0.0 );
        tFieldParameterLists.set( "radius", 0.5, 0.5, 0.5 );
        tFieldParameterLists.set( "discretization_mesh_index", -1 );

        // Set up geometry
        ADV_Manager                           tADVManager;
        Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tCircle = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Create geometry engine
        Geometry_Engine_Parameters tGeometryEngineParameters;
        tGeometryEngineParameters.mGeometries = { tCircle };
        Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

        // Get geometry back
        std::shared_ptr< Level_Set_Geometry > tStoredCircle = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( 0 ) );

        // Check field values at all nodes
        for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
        {
            // Get node coordinates
            Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

            // Check field value
            CHECK( tStoredCircle->get_field_value( tNodeIndex, { {} } ) ==    //
                    Approx( tCircle->get_field_value( tNodeIndex, tNodeCoordinates ) ) );

            // Check sensitivities
            CHECK_EQUAL(
                    tStoredCircle->get_dfield_dadvs( tNodeIndex, { {} } ),
                    tCircle->get_dfield_dadvs( tNodeIndex, tNodeCoordinates ), );
            CHECK_EQUAL(
                    tStoredCircle->get_determining_adv_ids( tNodeIndex, { {} } ),
                    tCircle->get_determining_adv_ids( tNodeIndex, tNodeCoordinates ), );
        }

        // Set new ADVs
        tADVManager.mADVs = { { 1.0, 1.0, 1.0 } };
        tGeometryEngine.set_advs( tADVManager.mADVs );
        tGeometryEngine.reset_mesh_information( tMesh );

        // Check field values at all nodes again
        for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
        {
            // Get node coordinates
            Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

            // Check field value
            CHECK( tStoredCircle->get_field_value( tNodeIndex, { {} } ) ==    //
                    Approx( tCircle->get_field_value( tNodeIndex, tNodeCoordinates ) ) );

            // Check sensitivities
            Matrix< DDRMat > tDummyCoordinates = { {} };
            CHECK_EQUAL(
                    tStoredCircle->get_dfield_dadvs( tNodeIndex, tDummyCoordinates ),
                    tCircle->get_dfield_dadvs( tNodeIndex, tNodeCoordinates ), );
            CHECK_EQUAL(
                    tStoredCircle->get_determining_adv_ids( tNodeIndex, tDummyCoordinates ),
                    tCircle->get_determining_adv_ids( tNodeIndex, tNodeCoordinates ), );
        }

        // Delete mesh pointer
        delete tMesh;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Field", "[gen], [field], [combined field]" )
    {
        // Design variable for x-component of circle centers, which will be shared.
        Design_Variable tCenterX( 0.0, 0.0, 0.0 );

        // Set up 2 circles
        Submodule_Parameter_Lists tParameterLists( "GEOMETRIES" );
        tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
        tParameterLists( 0 ).set( "center_x", tCenterX );
        tParameterLists( 0 ).set( "center_y", 1.0, 1.0, 1.0 );
        tParameterLists( 0 ).set( "radius", 1.0, 1.0, 1.0 );
        tParameterLists( 0 ).set( "name", "Circle 1" );

        tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
        tParameterLists( 1 ).set( "center_x", tCenterX );
        tParameterLists( 1 ).set( "center_y", 2.0, 2.0, 2.0 );
        tParameterLists( 1 ).set( "radius", 2.0, 2.0, 2.0 );
        tParameterLists( 1 ).set( "name", "Circle 2" );

        tParameterLists.add_parameter_list( gen::Field_Type::COMBINED_FIELDS );
        tParameterLists( 2 ).set( "dependencies", "Circle 1", "Circle 2" );

        // Create combined fields
        ADV_Manager                           tADVManager;
        Design_Factory                        tDesignFactory( tParameterLists, tADVManager );
        Vector< std::shared_ptr< Geometry > > tGeometries = tDesignFactory.get_geometries();

        // Should be only one total geometry
        REQUIRE( tGeometries.size() == 1 );
        std::shared_ptr< Level_Set_Geometry > tCombinedField = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometries( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 0.0, 0.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0 } };

        // Check field values
        CHECK( tCombinedField->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 2.0 ) - 2.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values TODO determining IDs
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -sqrt( 2.0 ) / 2.0, sqrt( 2.0 ) / 2.0, -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );

        // Change ADVs and coordinates
        tADVManager.mADVs( 0 ) = 1.0;
        tADVManager.mADVs( 3 ) = 2.0;
        tADVManager.mADVs( 4 ) = 3.0;
        tCoordinates0( 0 )     = 1.0;
        tCoordinates0( 1 )     = -1.0;
        tCoordinates1( 0 )     = 3.0;
        tCoordinates1( 1 )     = 1.0;
        tCoordinates2( 0 )     = 4.0;
        tCoordinates2( 1 )     = 2.0;

        // Check field values
        CHECK( tCombinedField->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 5.0 ) - 3.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), 1.0 / sqrt( 5.0 ), -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Field Array", "[gen], [field], [field array]" )
    {
        SECTION( "Circle Field Array (Number)" )
        {
            for ( bool tUseADVs : { false, true } )
            {
                // Create swiss cheese
                Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
                tFieldParameterLists.add_parameter_list( prm::create_field_array_parameter_list( gen::Field_Type::CIRCLE ) );
                tFieldParameterLists.set( "lower_bound_x", -2.0 );
                tFieldParameterLists.set( "upper_bound_x", 2.0 );
                tFieldParameterLists.set( "lower_bound_y", -1.0 );
                tFieldParameterLists.set( "upper_bound_y", 1.0 );
                tFieldParameterLists.set( "number_of_fields_x", 3 );
                tFieldParameterLists.set( "number_of_fields_y", 5 );
                tFieldParameterLists.set( "offset_per_row_x", 1.0 );
                if ( tUseADVs )
                {
                    tFieldParameterLists.set( "radius", 0.1, 0.1, 0.1 );
                }
                else
                {
                    tFieldParameterLists.set( "radius", 0.1 );
                }

                // Create swiss cheese
                ADV_Manager                           tADVManager;
                Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
                std::shared_ptr< Level_Set_Geometry > tSwissCheese = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

                // Radii to check
                Vector< real > tRadii;
                if ( tUseADVs )
                {
                    tRadii = { 0.1, 0.15, 0.2 };
                }
                else
                {
                    tRadii = { 0.1 };
                }

                // Check holes
                for ( real tR : tRadii )
                {
                    if ( tUseADVs )
                    {
                        tADVManager.mADVs( 0 ) = tR;
                    }
                    check_swiss_cheese( tSwissCheese, -2.0, -1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, -1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, -2.0, 0.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, -1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, -2.0, 1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, -1.0, -1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, -1.0, 0.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, -1.0, 1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 0.0, 0.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 0.0, 1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 1.0, -1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 1.0, 0.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 1.0, 1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 3.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 2.0, 0.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 3.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 2.0, 1.0, tR, tR );
                }
            }
        }

        SECTION( "Superellipse Field Array (Spacing)" )
        {
            // Create swiss cheese
            Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
            tFieldParameterLists.add_parameter_list( prm::create_field_array_parameter_list( gen::Field_Type::SUPERELLIPSE ) );
            tFieldParameterLists.set( "semidiameter_x", 0.2, 0.25, 0.3 );
            tFieldParameterLists.set( "semidiameter_y", 0.75, 1.0, 1.25 );
            tFieldParameterLists.set( "exponent", 4.0 );
            tFieldParameterLists.set( "lower_bound_x", -3.0 );
            tFieldParameterLists.set( "upper_bound_x", 3.0 );
            tFieldParameterLists.set( "lower_bound_y", -1.0 );
            tFieldParameterLists.set( "upper_bound_y", 1.0 );
            tFieldParameterLists.set( "minimum_spacing_x", 0.9 );
            tFieldParameterLists.set( "minimum_spacing_y", 2.5 );

            // Create swiss cheese
            ADV_Manager                           tADVManager;
            Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
            std::shared_ptr< Level_Set_Geometry > tSwissCheese = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

            // Check holes
            for ( real tSemiDX : { 0.2, 0.3 } )
            {
                for ( real tSemiDY : { 0.75, 1.25 } )
                {
                    tADVManager.mADVs( 0 ) = tSemiDX;
                    tADVManager.mADVs( 1 ) = tSemiDY;
                    check_swiss_cheese( tSwissCheese, -3.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -3.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, -3.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -2.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -2.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, -2.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -1.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -1.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, -1.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 0.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 0.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 1.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 1.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 1.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 2.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 2.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 3.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 3.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 3.0, 1.0, tSemiDX, tSemiDY, false );
                }
            }
        }

        SECTION( "Superellipsoid Field Array (Number + Spacing)" )
        {
            // Create swiss cheese
            Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
            tFieldParameterLists.add_parameter_list( prm::create_field_array_parameter_list( gen::Field_Type::SUPERELLIPSOID ) );
            tFieldParameterLists.set( "semidiameter_x", 0.2 );
            tFieldParameterLists.set( "semidiameter_y", 0.4 );
            tFieldParameterLists.set( "semidiameter_z", 0.6 );
            tFieldParameterLists.set( "exponent", 4.0 );
            tFieldParameterLists.set( "lower_bound_x", 1.0 );
            tFieldParameterLists.set( "upper_bound_x", 2.0 );
            tFieldParameterLists.set( "lower_bound_y", -2.0 );
            tFieldParameterLists.set( "upper_bound_y", 2.0 );
            tFieldParameterLists.set( "lower_bound_z", -3.0 );
            tFieldParameterLists.set( "upper_bound_z", 3.0 );
            tFieldParameterLists.set( "number_of_fields_x", 2 );
            tFieldParameterLists.set( "number_of_fields_y", 5 );
            tFieldParameterLists.set( "minimum_spacing_y", 1.4 );
            tFieldParameterLists.set( "number_of_fields_z", 5 );
            tFieldParameterLists.set( "minimum_spacing_z", 1.4 );
            tFieldParameterLists.set( "offset_per_row_y", 0.1 );
            tFieldParameterLists.set( "offset_per_row_z", -0.1 );

            // Create swiss cheese
            ADV_Manager                           tADVManager;
            Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
            std::shared_ptr< Level_Set_Geometry > tSwissCheese = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

            // Check holes
            for ( real iZOffset : { 0.0, -0.1 } )
            {
                real tXValue = 1.0 - 10 * iZOffset;
                check_swiss_cheese( tSwissCheese, tXValue, -2.0, -3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.9, -1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.8, 0.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.7, 1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.6, 3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.0, -3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.9, -1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.8, 0.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.7, 1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.6, 3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 0.0, -3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.1, -1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.2, 0.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.3, 1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.4, 3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 1.0, -3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.1, -1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.2, 0.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.3, 1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.4, 3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 2.0, -3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.1, -1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.2, 0.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.3, 1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.4, 3.0 + iZOffset, 0.2, 0.4, 0.6 );
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            bool                                         aCheck )
    {
        if ( aCheck )
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
        }
        else
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aZCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            real                                         aZSemidiameter,
            bool                                         aCheck )
    {
        if ( aCheck )
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter + aZSemidiameter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter - aZSemidiameter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
        }
        else
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter + aZSemidiameter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter - aZSemidiameter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // Remeshing supplies remapped fields for some geometries only. A geometry
    // without a matching field must still be discretized from its own field.
    TEST_CASE( "Discretization matches remapped fields by name", "[gen], [field], [distributed advs], [remapped field]" )
    {
        const Vector< std::string > tNames = { "first", "second" };
        const Vector< real >        tRadii = { 0.5, 0.25 };

        Module_Parameter_Lists tParameters( Module_Type::GEN );
        for ( uint iGeometry = 0; iGeometry < 2; iGeometry++ )
        {
            tParameters( GEN::GEOMETRIES ).add_parameter_list( gen::Field_Type::CIRCLE );
            tParameters( GEN::GEOMETRIES ).set( "name", tNames( iGeometry ) );
            tParameters( GEN::GEOMETRIES ).set( "center_x", 0.0 );
            tParameters( GEN::GEOMETRIES ).set( "center_y", 0.0 );
            tParameters( GEN::GEOMETRIES ).set( "radius", tRadii( iGeometry ) );
            tParameters( GEN::GEOMETRIES ).set( "discretization_mesh_index", 0 );
            tParameters( GEN::GEOMETRIES ).set( "discretization_lower_bound", -1.0 );
            tParameters( GEN::GEOMETRIES ).set( "discretization_upper_bound", 1.0 );
        }

        mtk::Interpolation_Mesh* tMesh = create_simple_mesh( 4, 4 );

        const mtk::Mesh_Pair tMeshPair(
                tMesh,
                mtk::create_integration_mesh_from_interpolation_mesh( tMesh->get_mesh_type(), tMesh ),
                true );

        // Reference ADVs, with both geometries discretized from their own fields
        Geometry_Engine tReferenceEngine( tParameters );
        tReferenceEngine.distribute_advs( tMeshPair );
        const Vector< real > tReferenceADVs = tReferenceEngine.get_advs();

        // Use the first geometry's field as the only remapped field
        Vector< std::shared_ptr< mtk::Field > > tRemappedFields = tReferenceEngine.get_mtk_fields();
        REQUIRE( tRemappedFields.size() == 2 );
        tRemappedFields.resize( 1 );
        REQUIRE( tRemappedFields( 0 )->get_label() == "first" );

        Geometry_Engine tEngine( tParameters );
        tEngine.distribute_advs( tMeshPair, tRemappedFields );
        const Vector< real > tADVs = tEngine.get_advs();

        REQUIRE( tADVs.size() == tReferenceADVs.size() );
        for ( uint iADV = 0; iADV < tADVs.size(); iADV++ )
        {
            CHECK( tADVs( iADV ) == Approx( tReferenceADVs( iADV ) ).margin( 1e-10 ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // B-spline surface meshes cannot move their design to a new mesh. This must be reported, as the
    // coefficients would otherwise be evaluated on the wrong mesh. The same mesh may be used repeatedly.
    TEST_CASE( "Discretized surface meshes cannot be remeshed", "[gen], [field], [distributed advs], [remeshed surface mesh]" )
    {
        if ( par_size() == 1 )
        {
            const bool tIsDiscretized = GENERATE( false, true );
            CAPTURE( tIsDiscretized );

            Module_Parameter_Lists tParameters( Module_Type::GEN );
            tParameters( GEN::GEOMETRIES ).add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tParameters( GEN::GEOMETRIES ).set( "file_path", moris::get_base_moris_dir() + "projects/GEN/test/data/triangle_sensitivity_oblique.obj" );
            tParameters( GEN::GEOMETRIES ).set( "intersection_tolerance", 1e-9 );
            tParameters( GEN::GEOMETRIES ).set( "discretization_mesh_index", tIsDiscretized ? 0 : -2 );
            tParameters( GEN::GEOMETRIES ).set( "discretization_lower_bound", -1.0 );
            tParameters( GEN::GEOMETRIES ).set( "discretization_upper_bound", 1.0 );

            auto tCreateMeshPair = []( uint aNumElements ) {
                mtk::Interpolation_Mesh* tMesh = create_simple_mesh( aNumElements, aNumElements );
                return std::make_unique< mtk::Mesh_Pair >(
                        tMesh, mtk::create_integration_mesh_from_interpolation_mesh( tMesh->get_mesh_type(), tMesh ), true );
            };
            const auto tMeshPair    = tCreateMeshPair( 4 );
            const auto tNewMeshPair = tCreateMeshPair( 6 );

            Geometry_Engine tEngine( tParameters );
            tEngine.distribute_advs( *tMeshPair );
            CHECK_NOTHROW( tEngine.distribute_advs( *tMeshPair ) );

            if ( tIsDiscretized )
            {
                CHECK_THROWS( tEngine.distribute_advs( *tNewMeshPair ) );
            }
            else
            {
                CHECK_NOTHROW( tEngine.distribute_advs( *tNewMeshPair ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // The designs passed in may hold several fields each, or none.
    TEST_CASE( "Level set updates its field dependencies", "[gen], [field], [level set dependencies]" )
    {
        auto tOldCircle = std::make_shared< Circle >( 0.0, 0.0, 0.5, "circle" );
        auto tNewCircle = std::make_shared< Circle >( 0.0, 0.0, 0.25, "circle" );
        auto tOther     = std::make_shared< Circle >( 1.0, 0.0, 0.5, "other" );

        Level_Set_Geometry tGeometry( std::make_shared< Scaled_Field >( tOldCircle, 2.0, "scaled" ) );

        const Matrix< DDRMat > tCoordinates = { { 1.0, 0.0 } };
        CHECK( tGeometry.get_field_value( 0, tCoordinates ) == Approx( 2.0 * tOldCircle->get_field_value( tCoordinates ) ) );

        tGeometry.update_dependencies( { std::make_shared< Level_Set_Geometry >( tOther ), std::make_shared< Level_Set_Geometry >( tNewCircle ) } );
        CHECK( tGeometry.get_field_value( 0, tCoordinates ) == Approx( 2.0 * tNewCircle->get_field_value( tCoordinates ) ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    // A geometry for which all points lie on the interface
    class Interface_Geometry : public Level_Set_Geometry
    {
      public:
        Interface_Geometry()
                : Level_Set_Geometry( std::make_shared< Circle >( 0.0, 0.0, 1.0 ) )
        {
        }

        Geometric_Region get_geometric_region( uint, const Matrix< DDRMat >& ) override
        {
            return Geometric_Region::INTERFACE;
        }

        Geometric_Region disambiguate_geometric_region( const Matrix< DDRMat >& ) override
        {
            return Geometric_Region::INTERFACE;
        }
    };

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Element phase on an unresolved interface", "[gen], [unresolved interface]" )
    {
        std::unique_ptr< mtk::Interpolation_Mesh > tMesh( create_simple_mesh( 2, 2 ) );
        auto                                       tCircle = std::make_shared< Level_Set_Geometry >( std::make_shared< Circle >( 10.0, 0.0, 1.0 ) );

        Geometry_Engine_Parameters tResolvedParameters;
        tResolvedParameters.mGeometries = { tCircle };
        Geometry_Engine tResolvedEngine( tMesh.get(), tResolvedParameters );
        CHECK( tResolvedEngine.get_element_phase_index( tMesh->get_mtk_cell( 0 ) ) == 1 );

        // The sign cannot be determined, which must be reported and not guessed
        Geometry_Engine_Parameters tParameters;
        tParameters.mGeometries = { tCircle, std::make_shared< Interface_Geometry >() };
        Geometry_Engine tEngine( tMesh.get(), tParameters );
        CHECK( tEngine.get_element_phase_index( tMesh->get_mtk_cell( 0 ) ) == MORIS_INDEX_MAX );
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
