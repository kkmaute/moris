/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Intersection_Surface_Mesh.cpp
 *
 */

#include "catch.hpp"
#include <cmath>
#include "paths.hpp"

#include "parameters.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"
#include "cl_GEN_Node_Manager.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "fn_norm.hpp"
#include "op_minus.hpp"

#define protected public
#define private public
#include "cl_GEN_Surface_Mesh_Geometry.hpp"
#undef protected
#undef private

#include "fn_check_equal.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Regularization - Isotropic Laplacian", "[gen], [pdv], [regularization], [isotropic laplacian]," )
    {
        if ( par_size() == 1 )
        {
            // get root from environment
            std::string tMorisRoot = moris::get_base_moris_dir();

            // Create parameter list for surface mesh geometry
            Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
            tFieldParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tFieldParameterLists.set( "file_path", tMorisRoot + "projects/GEN/test/data/triangle_sensitivity_oblique.obj" );
            tFieldParameterLists.set( "intersection_tolerance", 1e-9 );
            tFieldParameterLists.set( "regularization_type", gen::Regularization_Type::ISOTROPIC_LAPLACIAN );
            tFieldParameterLists.set( "regularization_factors", 0.1 );
            tFieldParameterLists.set( "regularization_iterations", 1 );

            // Create surface mesh parameters struct from parameter list
            Surface_Mesh_Parameters tParameters( tFieldParameterLists( 0 ) );

            // Dummy mesh
            mtk::Mesh* tMesh = nullptr;

            // Other parameters needed to create surface mesh, all dummy
            Vector< ADV >                 tADVs;
            ADV_Manager                   tADVManager;
            Node_Manager                  tNodeManager( tMesh );
            std::shared_ptr< Library_IO > tLibrary = nullptr;

            // Create surface mesh geometry
            Surface_Mesh_Geometry tGeom( tParameters, tNodeManager, tADVs, tADVManager, tLibrary );

            Matrix< DDRMat > tVertexCoordinatesExpected = { { 2.1, 0.3875, 0.9750, 1.2875 }, { 1.1750, 0.5, -.1750, 0.5 } };

            // Regularize the surface mesh
            tGeom.regularize();

            // Get the regularized vertex coordinates
            Matrix< DDRMat > tNewCoords = tGeom.get_all_vertex_coordinates();

            CHECK_EQUAL( tNewCoords, tVertexCoordinatesExpected, );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // Taubin smoothing is an isotropic Laplacian with one pass for each of its two factors
    TEST_CASE( "Surface Mesh Regularization - Taubin", "[gen], [pdv], [regularization], [taubin]," )
    {
        if ( par_size() == 1 )
        {
            const Regularization_Type tType = GENERATE( Regularization_Type::TAUBIN, Regularization_Type::ISOTROPIC_LAPLACIAN );

            // get root from environment
            std::string tMorisRoot = moris::get_base_moris_dir();

            // Create parameter list for surface mesh geometry
            Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
            tFieldParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tFieldParameterLists.set( "file_path", tMorisRoot + "projects/GEN/test/data/triangle_sensitivity_oblique.obj" );
            tFieldParameterLists.set( "intersection_tolerance", 1e-9 );
            tFieldParameterLists.set( "regularization_type", tType );
            tFieldParameterLists.set( "regularization_factors", 0.1, -.2 );
            tFieldParameterLists.set( "regularization_iterations", 2 );

            // Create surface mesh parameters struct from parameter list
            Surface_Mesh_Parameters tParameters( tFieldParameterLists( 0 ) );

            // Dummy mesh
            mtk::Mesh* tMesh = nullptr;

            // Other parameters needed to create surface mesh, all dummy
            Vector< ADV >                 tADVs;
            ADV_Manager                   tADVManager;
            Node_Manager                  tNodeManager( tMesh );
            std::shared_ptr< Library_IO > tLibrary = nullptr;

            // Create surface mesh geometry
            Surface_Mesh_Geometry tGeom( tParameters, tNodeManager, tADVs, tADVManager, tLibrary );

            Matrix< DDRMat > tVertexCoordinatesExpected = { { 2.46530, 0.05550, 1.00730, 1.22190 }, { 1.37480, 0.50, -0.37480, 0.50 } };

            // Regularize the surface mesh
            tGeom.regularize();

            // Get the regularized vertex coordinates
            Matrix< DDRMat > tNewCoords = tGeom.get_all_vertex_coordinates();

            CHECK_EQUAL( tNewCoords, tVertexCoordinatesExpected, );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    namespace
    {
        // Direction- and position-dependent scaling, neither zero nor one
        Vector< real > scale_vertex( const Matrix< DDRMat >& aCoordinates )
        {
            return { 0.6, 0.3 + 0.2 * aCoordinates( 0 ) };
        }

        // Explicit vertex movement for three ADVs; the scaling is part of the function
        Vector< real > move_vertex( const Matrix< DDRMat >& aCoordinates, const Vector< real >& aADVs )
        {
            return { aADVs( 0 ) + aADVs( 1 ) * aCoordinates( 1 ), aADVs( 2 ) * aCoordinates( 0 ) + aADVs( 0 ) * aADVs( 1 ) };
        }

        void differentiate_vertex( const Matrix< DDRMat >& aCoordinates, const Vector< real >& aADVs, Matrix< DDRMat >& aSensitivities )
        {
            const Vector< real > tScale = scale_vertex( aCoordinates );

            aSensitivities = { { tScale( 0 ), tScale( 0 ) * aCoordinates( 1 ), 0.0 },
                { tScale( 1 ) * aADVs( 1 ), tScale( 1 ) * aADVs( 0 ), tScale( 1 ) * aCoordinates( 0 ) } };
        }

        real average_neighbors( const Matrix< DDRMat >& aCoordinates, const Vector< moris_index >& aNeighbors, uint aDim )
        {
            real tSum = 0.0;
            for ( moris_index iNeighbor : aNeighbors )
            {
                tSum += aCoordinates( aDim, iNeighbor );
            }

            return tSum / aNeighbors.size();
        }

        // User-defined smoothing that is quadratic in the current coordinates and needs two factors in the same pass
        Matrix< DDRMat > smooth_quadratic(
                const Matrix< DDRMat >&                aCoordinates,
                const Matrix< DDRMat >&                aOriginalCoordinates,
                const Vector< Vector< moris_index > >& aFacetConnectivity,
                const Vector< Vector< moris_index > >& aVertexConnectivity,
                const Vector< real >&                  aFactors )
        {
            Matrix< DDRMat > tDisplacements( aCoordinates.n_rows(), aCoordinates.n_cols() );
            for ( uint iV = 0; iV < aCoordinates.n_cols(); iV++ )
            {
                for ( uint iDim = 0; iDim < aCoordinates.n_rows(); iDim++ )
                {
                    const real tCoordinate     = aCoordinates( iDim, iV );
                    tDisplacements( iDim, iV ) = ( aFactors( 0 ) + aFactors( 1 ) * tCoordinate ) * ( average_neighbors( aCoordinates, aVertexConnectivity( iV ), iDim ) - tCoordinate );
                }
            }

            return tDisplacements;
        }

        Matrix< DDRMat > differentiate_quadratic(
                const Matrix< DDRMat >&                aCoordinates,
                const Matrix< DDRMat >&                aOriginalCoordinates,
                const Vector< Vector< moris_index > >& aFacetConnectivity,
                const Vector< Vector< moris_index > >& aVertexConnectivity,
                const Vector< real >&                  aFactors,
                const uint                             aVertex,
                const uint                             aDependency )
        {
            const uint       tDims = aCoordinates.n_rows();
            Matrix< DDRMat > tSensitivity( tDims, tDims, 0.0 );
            for ( uint iDim = 0; iDim < tDims; iDim++ )
            {
                const real tCoordinate = aCoordinates( iDim, aVertex );
                const real tFactor     = aFactors( 0 ) + aFactors( 1 ) * tCoordinate;
                if ( aVertex == aDependency )
                {
                    tSensitivity( iDim, iDim ) = aFactors( 1 ) * ( average_neighbors( aCoordinates, aVertexConnectivity( aVertex ), iDim ) - tCoordinate ) - tFactor;
                }
                else
                {
                    tSensitivity( iDim, iDim ) = tFactor / aVertexConnectivity( aVertex ).size();
                }
            }

            return tSensitivity;
        }

        std::unique_ptr< Surface_Mesh_Geometry > create_smoothed_geometry(
                Regularization_Type   aType,
                const Vector< real >& aFactors,
                sint                  aIterations,
                const Vector< ADV >&  aADVs,
                Node_Manager&         aNodeManager,
                ADV_Manager&          aADVManager )
        {
            Submodule_Parameter_Lists tParameterLists( "GEOMETRIES" );
            tParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tParameterLists.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/test/data/triangle_sensitivity_oblique.obj" );
            tParameterLists.set( "intersection_tolerance", 1e-9 );
            tParameterLists.set( "regularization_type", aType );
            tParameterLists.set( "regularization_factors", aFactors );
            tParameterLists.set( "regularization_iterations", aIterations );

            return std::make_unique< Surface_Mesh_Geometry >( Surface_Mesh_Parameters( tParameterLists( 0 ) ), aNodeManager, aADVs, aADVManager, nullptr );
        }
    }    // namespace

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Regularization - Sensitivities", "[gen], [regularization], [regularization sensitivity]" )
    {
        if ( par_size() == 1 )
        {
            // Isotropic with one factor, Taubin, isotropic with three factors, and user-defined
            const uint tMethod     = GENERATE( 0u, 1u, 2u, 3u );
            const sint tIterations = GENERATE( 1, 2, 4 );
            CAPTURE( tMethod, tIterations );

            Vector< real >      tADVValues = { 0.05, -0.04, 0.03 };
            const Vector< ADV > tADVs      = { ADV( tADVValues, 0 ), ADV( tADVValues, 1 ), ADV( tADVValues, 2 ) };

            std::unique_ptr< mtk::Interpolation_Mesh > tMesh( create_simple_mesh( 2, 2 ) );
            Node_Manager                               tNodeManager( tMesh.get() );
            ADV_Manager                                tADVManager;

            const Vector< Vector< real > > tFactors = { { 0.2 }, { 0.2, -0.3 }, { 0.2, -0.1, 0.3 }, { 0.1, 0.2 } };

            auto tGeometry = create_smoothed_geometry(
                    tMethod == 1 ? Regularization_Type::TAUBIN : Regularization_Type::ISOTROPIC_LAPLACIAN,
                    tFactors( tMethod ),
                    tIterations,
                    tADVs,
                    tNodeManager,
                    tADVManager );
            tGeometry->get_discretization_scaling_user_defined = &scale_vertex;
            tGeometry->get_vertex_adv_dependency_user_defined  = &move_vertex;
            tGeometry->get_dvertex_dadv_user_defined           = &differentiate_vertex;
            if ( tMethod == 3 )
            {
                // Set directly, as there is no library to load the functions from
                tGeometry->mParameters.mRegularizationType = Regularization_Type::USER_DEFINED;
                tGeometry->regularize_mesh                 = &smooth_quadratic;
                tGeometry->regularization_sensitivity      = &differentiate_quadratic;
            }
            tGeometry->reset_nodal_data( tMesh.get() );

            auto tEvaluate = [ & ]() {
                tGeometry->import_advs( nullptr );
                return tGeometry->get_all_vertex_coordinates();
            };

            // Keep the analytic sensitivities before perturbing the ADVs
            tEvaluate();
            const uint                 tNumVertices = tGeometry->get_number_of_vertices();
            Vector< Matrix< DDRMat > > tSensitivities( tNumVertices, Matrix< DDRMat >( 2, 3, 0.0 ) );
            for ( uint iV = 0; iV < tNumVertices; iV++ )
            {
                REQUIRE( tGeometry->facet_vertex_depends_on_advs( iV ) );
                const Vector< sint >   tIds    = tGeometry->get_vertex_adv_ids( iV );
                const Matrix< DDRMat > tValues = tGeometry->get_dvertex_dadv( iV );
                REQUIRE( tIds.size() == tValues.n_cols() );
                for ( uint iColumn = 0; iColumn < tIds.size(); iColumn++ )
                {
                    for ( uint iDim = 0; iDim < 2; iDim++ )
                    {
                        tSensitivities( iV )( iDim, tIds( iColumn ) ) += tValues( iDim, iColumn );
                    }
                }
            }

            const real tStep = 1e-6;
            for ( uint iADV = 0; iADV < 3; iADV++ )
            {
                const real tValue                = tADVValues( iADV );
                tADVValues( iADV )               = tValue + tStep;
                const Matrix< DDRMat > tForward  = tEvaluate();
                tADVValues( iADV )               = tValue - tStep;
                const Matrix< DDRMat > tBackward = tEvaluate();
                tADVValues( iADV )               = tValue;

                for ( uint iV = 0; iV < tNumVertices; iV++ )
                {
                    for ( uint iDim = 0; iDim < 2; iDim++ )
                    {
                        CAPTURE( iADV, iV, iDim );
                        CHECK( tSensitivities( iV )( iDim, iADV ) == Approx( 0.5 * ( tForward( iDim, iV ) - tBackward( iDim, iV ) ) / tStep ).epsilon( 1e-7 ).margin( 1e-8 ) );
                    }
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // Each pass moves a vertex by scaling * factor * ( average of neighbors - vertex ).
    TEST_CASE( "Surface Mesh Regularization - Scaling is applied once", "[gen], [regularization], [regularization scaling]" )
    {
        if ( par_size() == 1 )
        {
            const bool           tIsTaubin = GENERATE( false, true );
            const Vector< real > tFactors  = tIsTaubin ? Vector< real >{ 0.1, -0.2 } : Vector< real >{ 0.1 };
            CAPTURE( tIsTaubin );

            Node_Manager tNodeManager( nullptr );
            ADV_Manager  tADVManager;
            auto         tGeometry = create_smoothed_geometry(
                    tIsTaubin ? Regularization_Type::TAUBIN : Regularization_Type::ISOTROPIC_LAPLACIAN, tFactors, 1, {}, tNodeManager, tADVManager );
            tGeometry->get_discretization_scaling_user_defined = &scale_vertex;

            // The scaling depends on the original coordinates, also in the second pass
            const Matrix< DDRMat > tOriginal = tGeometry->get_all_original_vertex_coordinates();
            Matrix< DDRMat >       tExpected = tOriginal;
            for ( const real tFactor : tFactors )
            {
                const Matrix< DDRMat > tBefore = tExpected;
                for ( uint iV = 0; iV < tGeometry->get_number_of_vertices(); iV++ )
                {
                    const Vector< real > tScale = scale_vertex( tOriginal.get_column( iV ) );
                    for ( uint iDim = 0; iDim < 2; iDim++ )
                    {
                        tExpected( iDim, iV ) += tFactor * tScale( iDim ) * ( average_neighbors( tBefore, tGeometry->get_vertex_connectivity( iV ), iDim ) - tBefore( iDim, iV ) );
                    }
                }
            }

            tGeometry->regularize();
            CHECK( norm( tGeometry->get_all_vertex_coordinates() - tExpected ) < 1e-12 );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Regularization - Invalid Taubin factors", "[gen], [regularization], [taubin]" )
    {
        if ( par_size() == 1 )
        {
            Node_Manager tNodeManager( nullptr );
            ADV_Manager  tADVManager;

            const Vector< Vector< real > > tInvalidFactors = { { 0.1 }, { 0.1, -0.2, 0.1 }, { -0.1, 0.2 }, { 0.2, -0.1 } };
            for ( const Vector< real >& iFactors : tInvalidFactors )
            {
                CHECK_THROWS( create_smoothed_geometry( Regularization_Type::TAUBIN, iFactors, 1, {}, tNodeManager, tADVManager ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // The shape can depend on B-spline fields or on a user-defined function, but not on both
    TEST_CASE( "Surface Mesh Parameters - One source of ADVs", "[gen], [surface mesh parameters]" )
    {
        const bool tHasMeshIndex = GENERATE( false, true );
        const bool tHasFunction  = GENERATE( false, true );
        CAPTURE( tHasMeshIndex, tHasFunction );

        Submodule_Parameter_Lists tParameters( "GEOMETRIES" );
        tParameters.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
        if ( tHasMeshIndex )
        {
            tParameters.set( "discretization_mesh_index", 0 );
        }
        if ( tHasFunction )
        {
            tParameters.set( "field_function_name", "Some_Function" );
        }

        if ( tHasMeshIndex and tHasFunction )
        {
            CHECK_THROWS( Surface_Mesh_Parameters( tParameters( 0 ) ) );
        }
        else
        {
            CHECK_NOTHROW( Surface_Mesh_Parameters( tParameters( 0 ) ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Regularization - Without ADVs", "[gen], [regularization], [regularization without advs]" )
    {
        if ( par_size() == 1 )
        {
            std::unique_ptr< mtk::Interpolation_Mesh > tMesh( create_simple_mesh( 2, 2 ) );
            Node_Manager                               tNodeManager( tMesh.get() );
            ADV_Manager                                tADVManager;
            auto                                       tGeometry = create_smoothed_geometry( Regularization_Type::ISOTROPIC_LAPLACIAN, { 0.1 }, 2, {}, tNodeManager, tADVManager );
            tGeometry->reset_nodal_data( tMesh.get() );

            // Smoothing starts from the unsmoothed shape in every design iteration
            tGeometry->import_advs( nullptr );
            const Matrix< DDRMat > tFirst = tGeometry->get_all_vertex_coordinates();
            CHECK( norm( tFirst - tGeometry->get_all_original_vertex_coordinates() ) > 0.1 );
            tGeometry->import_advs( nullptr );
            CHECK( norm( tGeometry->get_all_vertex_coordinates() - tFirst ) < 1e-12 );

            for ( uint iV = 0; iV < tGeometry->get_number_of_vertices(); iV++ )
            {
                CHECK_FALSE( tGeometry->facet_vertex_depends_on_advs( iV ) );
                CHECK( tGeometry->get_vertex_adv_ids( iV ).size() == 0 );
                CHECK( tGeometry->get_dvertex_dadv( iV ).n_cols() == 0 );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
