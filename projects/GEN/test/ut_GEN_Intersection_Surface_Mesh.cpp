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
#include "fn_eye.hpp"
#include "paths.hpp"

#include "cl_GEN_PDV_Host_Manager.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "cl_GEN_Intersection_Node.hpp"
#include "parameters.hpp"
#include "cl_GEN_Background_Node.hpp"
#include "cl_GEN_Parent_Node.hpp"
#include "cl_GEN_Basis_Node.hpp"
#include "op_minus.hpp"
#include "fn_cross.hpp"
#include "fn_dot.hpp"

#define protected public
#define private public
#include "cl_GEN_Geometry_Engine_Test.hpp"
#include "cl_GEN_Surface_Mesh_Geometry.hpp"
#include "cl_GEN_Intersection_Node_Surface_Mesh.hpp"
#undef protected
#undef private

#include "cl_HMR.hpp"
#include "cl_HMR_Mesh.hpp"
#include "cl_HMR_Mesh_Interpolation.hpp"
#include "cl_HMR_Mesh_Integration.hpp"
#include "fn_PRM_HMR_Parameters.hpp"

#include "fn_check_equal.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    static Vector< Matrix< DDRMat > > tQuadParametricCoordinates = {
        { { -1.0, -1.0 } },
        { { 1.0, -1.0 } },
        { { 1.0, 1.0 } },
        { { -1.0, 1.0 } }
    };

    static Vector< Matrix< DDRMat > > tHexParametricCoordinates = {
        { { -1.0, -1.0, -1.0 } },
        { { 1.0, -1.0, -1.0 } },
        { { 1.0, 1.0, -1.0 } },
        { { -1.0, 1.0, -1.0 } },
        { { -1.0, -1.0, 1.0 } },
        { { 1.0, -1.0, 1.0 } },
        { { 1.0, 1.0, 1.0 } },
        { { -1.0, 1.0, 1.0 } }
    };

    static Vector< Vector< uint > > tEdgeOrder = {
        { 0, 1 },
        { 1, 2 },
        { 2, 3 },
        { 3, 0 },
        { 4, 5 },
        { 5, 6 },
        { 6, 7 },
        { 7, 4 },
        { 0, 4 },
        { 1, 5 },
        { 2, 6 },
        { 3, 7 },
    };

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Engine 2D Surface Mesh Intersections", "[gen], [pdv], [intersection], [surface mesh geometry 2d]," )
    {
        if ( par_size() == 1 )
        {
            // get root from environment
            std::string tMorisRoot = moris::get_base_moris_dir();

            // Create mesh
            Module_Parameter_Lists tHMRParameters( Module_Type::HMR );

            tHMRParameters.set( "number_of_elements_per_dimension", 2, 1 );
            tHMRParameters.set( "domain_dimensions", 2.0, 1.0 );
            tHMRParameters.set( "domain_offset", 0.0, 0.0 );
            tHMRParameters.set( "lagrange_output_meshes", "0" );

            tHMRParameters.set( "lagrange_orders", "1" );
            tHMRParameters.set( "lagrange_pattern", "0" );
            tHMRParameters.set( "bspline_orders", "1" );
            tHMRParameters.set( "bspline_pattern", "0" );
            tHMRParameters.set( "lagrange_to_bspline", "0" );

            tHMRParameters.set( "pattern_initial_refinement", 0 );
            tHMRParameters.set( "truncate_bsplines", true );
            tHMRParameters.set( "refinement_buffer", 1 );
            tHMRParameters.set( "staircase_buffer", 1 );

            tHMRParameters.set( "severity_level", 2 );

            hmr::HMR tHMR( tHMRParameters );

            // initial refinement
            tHMR.perform_initial_refinement();
            tHMR.finalize();

            mtk::Interpolation_Mesh* tMesh = tHMR.create_interpolation_mesh( 0 );

            // surface mesh
            Submodule_Parameter_Lists tFieldParameterLists( "GEOMETRIES" );
            tFieldParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tFieldParameterLists.set( "file_path", tMorisRoot + "projects/GEN/test/data/triangle_sensitivity_oblique.obj" );
            tFieldParameterLists.set( "intersection_tolerance", 1e-9 );


            // Create geometry engine
            Geometry_Engine_Parameters tGeometryEngineParameters;
            ADV_Manager                tADVManager;
            Design_Factory             tDesignFactory( tFieldParameterLists, tADVManager );
            tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
            Geometry_Engine tGeometryEngine( tMesh, tGeometryEngineParameters );

            // Solution to is_intersected per element, per edge
            Vector< Vector< bool > > tIsEdgeIntersected = {
                { true, true, false, false },    // Element 0
                { true, false, false, true }     // Element 1
            };

            // Intersection local coordinates solutions
            Vector< real > tIntersectionLocalCoordinates = { { 0.5, 0.5625, -5.0 / 6.0, -0.5625 } };

            // Intersection global coordinates solutions
            Vector< Matrix< DDRMat > > tIntersectionGlobalCoordinates = {
                { { 0.75, 0.0 } },
                { { 1.0, 0.78125 } },
                { { 13.0 / 12.0, 0.0 } },
                { { 1.0, 0.78125 } }
            };

            uint tIntersectionCount = 0;
            for ( uint iElementIndex = 0; iElementIndex < 2; iElementIndex++ )
            {
                // Node indices per element
                Matrix< IndexMat > tSignedNodeIndices = tMesh->get_nodes_connected_to_element_loc_inds( iElementIndex );
                Matrix< DDUMat >   tNodeIndices( 4, 1 );
                for ( uint iNode = 0; iNode < 4; iNode++ )
                {
                    tNodeIndices( iNode ) = tSignedNodeIndices( iNode );
                }

                for ( uint iNodeNumber = 0; iNodeNumber < 4; iNodeNumber++ )
                {
                    // Get the geometry engine result
                    bool tIntersected = tGeometryEngine.is_intersected_by_active_geometry( { { tSignedNodeIndices( iNodeNumber ), tSignedNodeIndices( ( iNodeNumber + 1 ) % 4 ) } } );

                    // check that these are equal
                    REQUIRE( tIntersected == tIsEdgeIntersected( iElementIndex )( iNodeNumber ) );

                    // Check queued intersection
                    if ( tIntersected )
                    {
                        // Queue intersection
                        bool tQueryIntersected = tGeometryEngine.queue_intersection(
                                tSignedNodeIndices( iNodeNumber ),
                                tSignedNodeIndices( ( iNodeNumber + 1 ) % 4 ),
                                tQuadParametricCoordinates( iNodeNumber ),
                                tQuadParametricCoordinates( ( iNodeNumber + 1 ) % 4 ),
                                tNodeIndices,
                                mtk::Geometry_Type::QUAD,
                                mtk::Interpolation_Order::LINEAR );

                        // Check that the query was successful
                        CHECK( tQueryIntersected == tIsEdgeIntersected( iElementIndex )( iNodeNumber ) );

                        // Check parents
                        bool tFirstParentOnInterface  = false;
                        bool tSecondParentOnInterface = false;

                        CHECK( tGeometryEngine.queued_intersection_first_parent_on_interface() == tFirstParentOnInterface );
                        CHECK( tGeometryEngine.queued_intersection_second_parent_on_interface() == tSecondParentOnInterface );

                        // See if local coordinate is a number
                        real tLocalCoordinate = tGeometryEngine.get_queued_intersection_local_coordinate();

                        // Ensure the local coordinate is a number
                        REQUIRE( !std::isnan( tLocalCoordinate ) );

                        CHECK( tLocalCoordinate == Approx( tIntersectionLocalCoordinates( tIntersectionCount ) ).margin( 1e-9 ) );

                        // Check global coordinates
                        CHECK_EQUAL( tGeometryEngine.get_queued_intersection_global_coordinates(), tIntersectionGlobalCoordinates( tIntersectionCount ), );

                        // Admit intersection
                        tGeometryEngine.admit_queued_intersection();
                        tIntersectionCount++;
                    }
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // Local coordinate, in [-1, 1], at which an edge crosses the plane of a triangle
    static real intersect_edge_with_plane(
            const Matrix< DDRMat >& aFirst,
            const Matrix< DDRMat >& aSecond,
            const Matrix< DDRMat >& aVertices )
    {
        const Matrix< DDRMat > tVertex     = aVertices.get_column( 0 );
        const Matrix< DDRMat > tFirstEdge  = aVertices.get_column( 1 ) - aVertices.get_column( 0 );
        const Matrix< DDRMat > tSecondEdge = aVertices.get_column( 2 ) - aVertices.get_column( 0 );
        const Matrix< DDRMat > tNormal     = cross( tFirstEdge, tSecondEdge );

        real tNumerator   = 0.0;
        real tDenominator = 0.0;
        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            tNumerator += tNormal( iDim ) * ( tVertex( iDim ) - aFirst( iDim ) );
            tDenominator += tNormal( iDim ) * ( aSecond( iDim ) - aFirst( iDim ) );
        }

        return 2.0 * tNumerator / tDenominator - 1.0;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Engine 3D Surface Mesh Intersections", "[gen], [pdv], [intersection], [surface mesh geometry 3d]," )
    {
        // get root from environment
        std::string tMorisRoot = moris::get_base_moris_dir();

        // HMR parameters
        Module_Parameter_Lists tHMRParameters( Module_Type::HMR );

        tHMRParameters.set( "number_of_elements_per_dimension", 2, 2, 2 );
        tHMRParameters.set( "domain_dimensions", 2.0, 2.0, 2.0 );
        tHMRParameters.set( "domain_offset", 0.0, 0.0, 0.0 );
        tHMRParameters.set( "lagrange_output_meshes", "0" );

        tHMRParameters.set( "lagrange_orders", "1" );
        tHMRParameters.set( "lagrange_pattern", "0" );
        tHMRParameters.set( "bspline_orders", "1" );
        tHMRParameters.set( "bspline_pattern", "0" );

        tHMRParameters.set( "lagrange_to_bspline", "0" );

        tHMRParameters.set( "truncate_bsplines", true );
        tHMRParameters.set( "refinement_buffer", 1 );
        tHMRParameters.set( "staircase_buffer", 1 );
        tHMRParameters.set( "pattern_initial_refinement", 0 );

        tHMRParameters.set( "severity_level", 2 );

        // Create HMR
        hmr::HMR tHMR( tHMRParameters );

        // initial refinement
        tHMR.perform_initial_refinement();
        tHMR.finalize();

        mtk::Interpolation_Mesh* tMesh = tHMR.create_interpolation_mesh( 0 );

        // surface mesh
        Submodule_Parameter_Lists tSurfaceMeshParameterList( "GEOMETRIES" );
        tSurfaceMeshParameterList.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
        tSurfaceMeshParameterList.set( "file_path", tMorisRoot + "projects/GEN/test/data/tetra.obj" );
        tSurfaceMeshParameterList.set( "intersection_tolerance", 1e-8 );

        // Create geometry engine
        Geometry_Engine_Parameters tGeometryEngineParameters;
        ADV_Manager                tADVManager;
        Design_Factory             tDesignFactory( tSurfaceMeshParameterList, tADVManager );
        tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
        Geometry_Engine tGeometryEngine( tMesh, tGeometryEngineParameters );

        // Solution to is_intersected per element, per edge
        Vector< Vector< bool > > tIsEdgeIntersected = {
            { false, false, false, false, false, false, false, false, false, false, false, false },    // Element 0
            { false, false, false, false, false, false, false, false, false, false, false, false },    // Element 1
            { false, false, false, false, false, false, false, false, false, false, false, false },    // Element 2
            { false, true, true, false, false, false, false, false, false, false, true, false },       // Element 3
            { false, false, false, false, false, false, false, false, false, false, false, false },    // Element 4
            { false, false, false, false, false, false, false, false, false, false, false, false },    // Element 5
            { false, false, false, false, false, false, false, false, false, false, false, false },    // Element 6
            { false, false, false, false, false, false, false, false, false, false, false, false },    // Element 7
        };

        // Intersection local coordinates solutions
        Vector< real > tIntersectionLocalCoordinates = { 0.045454545454545454, 0.291666666666667, -0.642857142857142 };

        // Intersection global coordinates solutions
        Vector< Matrix< DDRMat > > tIntersectionGlobalCoordinates = {
            { { 2.0, 1.522727272727272727272727, 0.0 } },
            { { 1.354166666666666666, 2.0, 0.0 } },
            { { 2.0, 2.0, 0.178571428571429 } }
        };

        uint tIntersectionCount = 0;
        for ( uint iElementIndex = 0; iElementIndex < 8; iElementIndex++ )
        {
            // Node indices per element
            Matrix< IndexMat > tSignedNodeIndices = tMesh->get_nodes_connected_to_element_loc_inds( iElementIndex );
            Matrix< DDUMat >   tNodeIndices( 8, 1 );
            for ( uint iNode = 0; iNode < 8; iNode++ )
            {
                tNodeIndices( iNode ) = tSignedNodeIndices( iNode );
            }

            for ( uint iEdgeNumber = 0; iEdgeNumber < 12; iEdgeNumber++ )
            {

                // Get the geometry engine result
                bool tIntersected = tGeometryEngine.is_intersected_by_active_geometry( { { tSignedNodeIndices( tEdgeOrder( iEdgeNumber )( 0 ) ), tSignedNodeIndices( tEdgeOrder( iEdgeNumber )( 1 ) ) } } );

                // check that these are equal
                REQUIRE( tIntersected == tIsEdgeIntersected( iElementIndex )( iEdgeNumber ) );

                // Check queued intersection
                if ( tIntersected )
                {
                    // Queue intersection
                    bool tQueryIntersected = tGeometryEngine.queue_intersection(
                            tSignedNodeIndices( tEdgeOrder( iEdgeNumber )( 0 ) ),
                            tSignedNodeIndices( tEdgeOrder( iEdgeNumber )( 1 ) ),
                            tHexParametricCoordinates( tEdgeOrder( iEdgeNumber )( 0 ) ),
                            tHexParametricCoordinates( tEdgeOrder( iEdgeNumber )( 1 ) ),
                            tNodeIndices,
                            mtk::Geometry_Type::HEX,
                            mtk::Interpolation_Order::LINEAR );

                    // Check that the query was successful
                    CHECK( tQueryIntersected == tIsEdgeIntersected( iElementIndex )( iEdgeNumber ) );

                    // Check parents
                    bool tFirstParentOnInterface  = false;
                    bool tSecondParentOnInterface = false;

                    CHECK( tGeometryEngine.queued_intersection_first_parent_on_interface() == tFirstParentOnInterface );
                    CHECK( tGeometryEngine.queued_intersection_second_parent_on_interface() == tSecondParentOnInterface );

                    // See if local coordinate is a number
                    real tLocalCoordinate = tGeometryEngine.get_queued_intersection_local_coordinate();

                    // Ensure the local coordinate is a number
                    REQUIRE( !std::isnan( tLocalCoordinate ) );

                    CHECK( tLocalCoordinate == Approx( tIntersectionLocalCoordinates( tIntersectionCount ) ).margin( 1e-9 ) );

                    CHECK_EQUAL( tGeometryEngine.get_queued_intersection_global_coordinates(), tIntersectionGlobalCoordinates( tIntersectionCount ), );

                    // Compare the sensitivity with respect to the facet vertices to finite differences
                    auto* tNode = dynamic_cast< Intersection_Node_Surface_Mesh* >( tGeometryEngine.mQueuedIntersectionNode );
                    REQUIRE( tNode != nullptr );
                    const Matrix< DDRMat > tSensitivity = tNode->compute_dxi_dfacet();
                    const Matrix< DDRMat > tFirst       = tNode->get_first_parent_node().get_global_coordinates();
                    const Matrix< DDRMat > tSecond      = tNode->get_second_parent_node().get_global_coordinates();
                    Matrix< DDRMat >       tVertices    = tNode->mInterfaceGeometry.get_all_vertex_coordinates_of_facet( tNode->mParentFacet );
                    CHECK( intersect_edge_with_plane( tFirst, tSecond, tVertices ) == Approx( tLocalCoordinate ).margin( 1e-9 ) );

                    const real tStep = 1e-6;
                    for ( uint iVertex = 0; iVertex < 3; iVertex++ )
                    {
                        for ( uint iDim = 0; iDim < 3; iDim++ )
                        {
                            CAPTURE( iVertex, iDim );
                            const real tCoordinate       = tVertices( iDim, iVertex );
                            tVertices( iDim, iVertex )   = tCoordinate + tStep;
                            const real tForward          = intersect_edge_with_plane( tFirst, tSecond, tVertices );
                            tVertices( iDim, iVertex )   = tCoordinate - tStep;
                            const real tBackward         = intersect_edge_with_plane( tFirst, tSecond, tVertices );
                            tVertices( iDim, iVertex )   = tCoordinate;
                            const real tFiniteDifference = 0.5 * ( tForward - tBackward ) / tStep;
                            CHECK( tSensitivity( iDim, iVertex ) == Approx( tFiniteDifference ).epsilon( 1e-6 ).margin( 1e-8 ) );
                        }
                    }

                    // Admit intersection
                    tGeometryEngine.admit_queued_intersection();
                    tIntersectionCount++;
                }
            }
        }

        // An edge that misses the surface has no intersection. The search must stop
        // with an error and must not leave its loosened tolerance behind.
        const auto tGeometry  = std::dynamic_pointer_cast< Surface_Mesh_Geometry >( tGeometryEngine.mGeometries( 0 ) );
        const real tTolerance = tGeometry->Surface_Mesh::get_intersection_tolerance();
        REQUIRE( tTolerance == Approx( 1e-8 ) );

        const Matrix< IndexMat > tNodes = tMesh->get_nodes_connected_to_element_loc_inds( 0 );
        Matrix< DDUMat >         tNodeIndices( 8, 1 );
        for ( uint iNode = 0; iNode < 8; iNode++ )
        {
            tNodeIndices( iNode ) = tNodes( iNode );
        }
        CHECK_THROWS( tGeometryEngine.queue_intersection(
                tNodes( 0 ),
                tNodes( 1 ),
                tHexParametricCoordinates( 0 ),
                tHexParametricCoordinates( 1 ),
                tNodeIndices,
                mtk::Geometry_Type::HEX,
                mtk::Interpolation_Order::LINEAR ) );
        CHECK( tGeometry->Surface_Mesh::get_intersection_tolerance() == tTolerance );
    }
}    // namespace moris::gen
