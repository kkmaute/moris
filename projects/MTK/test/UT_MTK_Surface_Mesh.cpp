/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 */

#include "catch.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Cell_ISC.hpp"
#include "cl_MTK_Cell_Info_Quad4.hpp"
#include "op_times.hpp"
#include "op_plus.hpp"
#include "op_minus.hpp"
#include "fn_norm.hpp"
#include "cl_MTK_Space_Interpolator.hpp"
#include "cl_MTK_Ray_Line_Intersection.hpp"
#include "cl_MTK_Cell_Info_Quad9.hpp"
#include "cl_MTK_Cell_Info_Factory.hpp"
#include "cl_MTK_Cell_Info_Hex8.hpp"
#include "cl_MTK_Cell_Info_Tet4.hpp"
#include "fn_MTK_Param_Assert.hpp"
#include "cl_MTK_Surface_Mesh.hpp"
#include "cl_MTK_Vertex_Proxy.hpp"
#include "cl_MTK_Vertex_DataBase.hpp"
#include "cl_MTK_Cell_DataBase.hpp"
#include "cl_MTK_Cell_Cluster_DataBase.hpp"
#include "cl_MTK_Side_Cluster_DataBase.hpp"
#include "cl_MTK_Side_Cluster_ISC_Impl.hpp"
#include "cl_MTK_Mesh_DataBase_IG.hpp"
#include "cl_MTK_Side_Set.hpp"
#include "cl_Json_Object.hpp"
#include "fn_trans.hpp"
#include <exception>
#include <optional>
#include <ostream>
#include <string>

// Exercise incremental face registration before geometry and normal evaluation.
#define private public
#include "fn_MTK_Integration_Surface_Mesh_Factory.hpp"
#undef private

#include "fn_MTK_Gather_Surface_Mesh_Arrays.hpp"
#include "cl_MTK_QuadraturePointMapper_Ray.hpp"
#include "cl_MTK_Set_Communicator.hpp"
#if MORIS_HAVE_ARBORX
#include "fn_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#endif

namespace moris::mtk
{
    class Surface_Test_Mesh : public Integration_Mesh_DataBase_IG
    {
      public:
        Matrix< DDRMat > mFixtureCoordinates;

        uint get_spatial_dim() const override
        {
            return std::max< uint >( 2, mFixtureCoordinates.n_rows() );
        }

        Matrix< DDRMat > get_node_coordinate( moris_index aNodeIndex ) const override
        {
            return mFixtureCoordinates.get_column( aNodeIndex );
        }
    };

    TEST_CASE( "MTK surface face registration", "[MTK],[surface_face_registration]" )
    {
        // A single QUAD4 contributes one edge to the contact surface. Repeated
        // registration must preserve its connectivity; a different edge or
        // cluster must be rejected rather than silently losing a contribution.
        Surface_Test_Mesh             tMesh;
        Vector< Side_Set const * >    tSideSets;
        Integration_Surface_Mesh_Data tSurface( &tMesh, tSideSets );
        auto                          tInfo = std::make_shared< Cell_Info_Quad4 >();
        Matrix< DDRMat >              tCoordinates;
        tInfo->get_loc_coords_of_cell( tCoordinates );

        Vector< Vertex_Proxy > tVertices( 4 );
        Vector< Vertex * >     tPointers( 4 );
        for ( uint i = 0; i < 4; ++i )
        {
            tVertices( i ).mVertexInd   = i;
            tVertices( i ).mVertexCoord = tCoordinates.get_row( i );
            tPointers( i )              = &tVertices( i );
        }

        Cell_ISC                                  tCell( 42, 17, 0, tInfo, tPointers );
        map< moris_index, Vector< moris_index > > tNeighbors;
        tSurface.mClusterToCellIndices.resize( 2 );
        tSurface.initialize_facet( tNeighbors, &tCell, 0, 0 );

        auto const tCheckOriginalFace = [ & ]() {
            REQUIRE( tSurface.get_number_of_facets() == 1 );
            REQUIRE( tSurface.mLocalToGlobalVertexIndex.size() == 2 );
            REQUIRE( tSurface.mLocalToGlobalCellIndex( 0 ) == 17 );
            REQUIRE( tSurface.mGlobalToLocalCellIndex.at( 17 ) == 0 );
            REQUIRE( tSurface.mCellToClusterIndices( 0 ) == 0 );
            REQUIRE( tSurface.mCellSideOrdinals( 0 ) == 0 );
            REQUIRE( tSurface.mClusterToCellIndices( 0 ).size() == 1 );
            REQUIRE( tSurface.mClusterToCellIndices( 1 ).empty() );

            auto const tFaceVertices    = tCell.get_geometric_vertices_on_side_ordinal( 0 );
            auto const tSurfaceVertices = tSurface.mFacetToVertexIndices( 0 );

            REQUIRE( tSurfaceVertices.size() == 2 );

            for ( uint i = 0; i < 2; ++i )
            {
                REQUIRE( tSurface.mLocalToGlobalVertexIndex( tSurfaceVertices( i ) ) == tFaceVertices( i )->get_index() );
                REQUIRE( tNeighbors[ tFaceVertices( i )->get_index() ].size() == 1 );
            }
        };

        tCheckOriginalFace();
        tSurface.initialize_facet( tNeighbors, &tCell, 0, 0 );
        tCheckOriginalFace();

        REQUIRE_THROWS( tSurface.initialize_facet( tNeighbors, &tCell, 1, 0 ) );
        tCheckOriginalFace();

        REQUIRE_THROWS( tSurface.initialize_facet( tNeighbors, &tCell, 0, 1 ) );
        tCheckOriginalFace();
    }

    TEST_CASE( "MTK contact surface can be empty on some ranks", "[MTK][empty_contact_surface]" )
    {
        // Rank zero owns a QUAD4 contact edge. Other ranks have the same
        // side set with no local clusters, including the gather root.
        Surface_Test_Mesh tMesh;
        auto              tInfo = std::make_shared< Cell_Info_Quad4 >();
        Matrix< DDRMat >  tCoordinates;
        tInfo->get_loc_coords_of_cell( tCoordinates );
        tMesh.mFixtureCoordinates = trans( tCoordinates );

        Vector< Vertex_Proxy >  tVertices( 4 );
        Vector< Vertex* >       tPointers( 4 );
        Vector< const Vertex* > tClusterVertices( 4 );
        for ( uint i = 0; i < 4; ++i )
        {
            tVertices( i ).mVertexId    = i + 1;
            tVertices( i ).mVertexInd   = i;
            tVertices( i ).mVertexCoord = tCoordinates.get_row( i );
            tPointers( i )              = &tVertices( i );
            tClusterVertices( i )       = &tVertices( i );
        }

        Cell_ISC                 tCell( 42, 17, 0, tInfo, tPointers );
        Side_Cluster_ISC         tCluster( true, &tCell, { &tCell }, { { 0 } }, tClusterVertices, tCoordinates );
        Vector< const Cluster* > tLocalClusters;
        if ( par_rank() == 0 )
        {
            tLocalClusters.push_back( &tCluster );
        }

        Side_Set                  tSideSet( "contact", tLocalClusters, { { 0 } }, 2 );
        Vector< const Side_Set* > tSideSets = { &tSideSet };

        // Ranks without clusters receive the cell information from rank zero
        Vector< Set* >         tSetsToCommunicate = { &tSideSet };
        const Set_Communicator tCommunicator( tSetsToCommunicate );
        CHECK( tSideSet.get_interpolation_cell_geometry_type() == Geometry_Type::QUAD );
        CHECK( tSideSet.get_interpolation_cell_interpolation_order() == Interpolation_Order::LINEAR );
        CHECK( tSideSet.get_integration_cell_interpolation_order() == Interpolation_Order::LINEAR );

        std::optional< Integration_Surface_Mesh > tSurface;
        std::string                               tConstructionError;
        try
        {
            Integration_Surface_Mesh_Data tData( &tMesh, tSideSets );
            tSurface.emplace( tData );
        } catch ( const std::exception& aError )
        {
            tConstructionError = aError.what();
        }

        // Report a construction failure on all ranks before entering the gather.
        INFO( tConstructionError );
        REQUIRE( sum_all( static_cast< sint >( tSurface.has_value() ) ) == par_size() );
        CHECK( tSurface->get_spatial_dimension() == 2 );
        CHECK( tSurface->get_number_of_facets() == ( par_rank() == 0 ? 1 : 0 ) );

        Vector< Matrix< IndexMat > > tCells;
        Matrix< IndexMat >           tCellIds;
        Matrix< IndexMat >           tCellOwners;
        Matrix< IndexMat >           tVertexIds;
        Matrix< DDRMat >             tVertexCoordinates;
        Matrix< DDRMat >             tVertexDisplacements;
        gather_surface_mesh_arrays( *tSurface, tCells, tCellIds, tCellOwners, tVertexIds, tVertexCoordinates, tVertexDisplacements, par_size() - 1 );

        REQUIRE( tCells.size() == 1 );
        REQUIRE( tCellIds.numel() == 1 );
        REQUIRE( tCellOwners.numel() == 1 );
        CHECK( tCellIds( 0 ) == 17 );
        CHECK( tCellOwners( 0 ) == 0 );
        CHECK( tVertexIds.numel() == 2 );
        CHECK( tVertexCoordinates.n_rows() == 2 );
        CHECK( tVertexCoordinates.n_cols() == 2 );
    }

    //--------------------------------------------------------------------------------------------------------------

    // Expose the source points, which carry the nonlinear contact normals.
    class Source_Point_Mapper : public QuadraturePointMapper_Ray
    {
      public:
        using QuadraturePointMapper_Ray::initialize_source_points;
        using QuadraturePointMapper_Ray::QuadraturePointMapper_Ray;

        MappingResult map( moris_index aSourceSideSetIndex, Matrix< DDRMat > const & aParametricCoordinate, real, real ) const override
        {
            return this->initialize_source_points( aSourceSideSetIndex, aParametricCoordinate );
        }
    };

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK geometric side vertices exclude midside nodes", "[MTK],[geometric_side_vertices]" )
    {
        auto                   tInfo = std::make_shared< Cell_Info_Quad9 >();
        Vector< Vertex_Proxy > tVertices( 9 );
        Vector< Vertex* >      tPointers( 9 );
        for ( uint i = 0; i < 9; ++i )
        {
            tVertices( i ).mVertexId  = i + 1;
            tVertices( i ).mVertexInd = i;
            tPointers( i )            = &tVertices( i );
        }

        const Cell_ISC tCell( 1, 0, 0, tInfo, tPointers );
        for ( moris_index iSide = 0; iSide < 4; ++iSide )
        {
            const auto tCorners = tCell.get_geometric_vertices_on_side_ordinal( iSide );
            REQUIRE( tCorners.size() == 2 );
            CHECK( tCorners( 0 )->get_index() == iSide );
            CHECK( tCorners( 1 )->get_index() == ( iSide + 1 ) % 4 );
            CHECK( tCell.get_vertices_on_side_ordinal( iSide ).size() == 3 );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // Rotated and sheared affine cells have a nonsymmetric Jacobian, so the
    // derivatives along the contact facet distinguish it from its transpose.
    TEST_CASE( "MTK nonlinear ray hits a rotated and displaced cell", "[MTK],[contact_skewed_cell]" )
    {
        const Matrix< DDRMat > tGeometryMap     = { { 0.2, -1.0 }, { 1.0, 0.3 } };
        const Matrix< DDRMat > tDisplacementMap = { { 0.0, -0.1 }, { 0.2, 0.05 } };

        Matrix< DDRMat > tParametric;
        Cell_Info_Quad4().get_loc_coords_of_cell( tParametric );

        const Interpolation_Rule tRule(
                Geometry_Type::QUAD,
                Interpolation_Type::LAGRANGE,
                Interpolation_Order::LINEAR,
                Interpolation_Type::UNDEFINED,
                Interpolation_Order::UNDEFINED );
        Space_Interpolator tGeometry( tRule );
        tGeometry.set_space_coeff( tParametric * trans( tGeometryMap ) );
        tGeometry.set_space_param_coeff( tParametric );
        Space_Interpolator tDisplacement( tRule );
        tDisplacement.set_space_coeff( tParametric * trans( tDisplacementMap ) );
        tDisplacement.set_space_param_coeff( tParametric );

        // Aim at a known point on the lower edge of the displaced cell.
        const real             tEta       = 0.3;
        const real             tRayLength = 0.7;
        const Matrix< DDRMat > tEdge      = { { -1.0, -1.0 }, { 1.0, -1.0 } };
        const Matrix< DDRMat > tHit       = ( tGeometryMap + tDisplacementMap ) * Matrix< DDRMat >{ { tEta }, { -1.0 } };
        Matrix< DDRMat >       tDirection = { { -0.8 }, { 0.6 } };
        Matrix< DDRMat >       tOrigin    = tHit - tRayLength * tDirection;

        Ray_Line_Intersection tRay( 2 );
        tRay.perform_nonlinear_raytracing( tGeometry, tDisplacement, tOrigin, tDirection, tEdge );

        REQUIRE( tRay.has_intersection() );
        CHECK( tRay.get_intersection_parametric()( 0 ) == Approx( tEta ) );
        CHECK( tRay.get_signed_ray_length() == Approx( tRayLength ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK contact normal on a rotated and sheared cell", "[MTK],[contact_skewed_cell]" )
    {
        if ( par_size() == 1 )
        {
            const Matrix< DDRMat > tGeometryMap = { { 0.2, -1.0 }, { 1.0, 0.3 } };

            Surface_Test_Mesh tMesh;
            auto              tInfo = std::make_shared< Cell_Info_Quad4 >();
            Matrix< DDRMat >  tParametric;
            tInfo->get_loc_coords_of_cell( tParametric );
            const Matrix< DDRMat > tCoordinates = tParametric * trans( tGeometryMap );
            tMesh.mFixtureCoordinates           = trans( tCoordinates );

            Vector< Vertex_Proxy >  tVertices( 4 );
            Vector< Vertex* >       tPointers( 4 );
            Vector< const Vertex* > tClusterVertices( 4 );
            for ( uint i = 0; i < 4; ++i )
            {
                tVertices( i ).mVertexId    = i + 1;
                tVertices( i ).mVertexInd   = i;
                tVertices( i ).mVertexCoord = tCoordinates.get_row( i );
                tPointers( i )              = &tVertices( i );
                tClusterVertices( i )       = &tVertices( i );
            }

            Cell_ISC                  tCell( 1, 0, 0, tInfo, tPointers );
            Side_Cluster_ISC          tCluster( true, &tCell, { &tCell }, { { 0 } }, tClusterVertices, tParametric );
            Vector< const Cluster* >  tClusters = { &tCluster };
            Side_Set                  tSideSet( "contact", tClusters, { { 0 } }, 2 );
            Vector< const Side_Set* > tSideSets = { &tSideSet };

            const Source_Point_Mapper tMapper( &tMesh, tSideSets, { { 0, 0 } } );
            const MappingResult       tResult = tMapper.map( 0, { { -0.5, 0.5 } }, -1.0, 1.0 );

            // The lower edge maps to the first Jacobian column; rotate it clockwise.
            Matrix< DDRMat > tNormal = { { tGeometryMap( 1, 0 ) }, { -tGeometryMap( 0, 0 ) } };
            tNormal                  = 1.0 / norm( tNormal ) * tNormal;
            for ( uint iPoint = 0; iPoint < 2; ++iPoint )
            {
                CHECK( norm( tResult.mNormalsNonlinear.get_column( iPoint ) - tNormal ) < 1e-12 );
                CHECK( norm( tResult.mNormals.get_column( iPoint ) - tNormal ) < 1e-12 );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK parametric bounds include the third coordinate", "[MTK],[parametric_bounds]" )
    {
        CHECK_NOTHROW( assert_param_in_bounds_box( { { -1.0 }, { 0.5 }, { -0.5 } }, "test" ) );
        CHECK_NOTHROW( assert_param_in_bounds_simplex( { { 0.25 }, { 0.25 }, { 0.5 } }, "test" ) );

#ifdef MORIS_HAVE_DEBUG
        CHECK_THROWS( assert_param_in_bounds_box( { { 0.0 }, { 0.0 }, { -1.1 } }, "test" ) );
        CHECK_THROWS( assert_param_in_bounds_simplex( { { 0.0 }, { 0.0 }, { -0.1 } }, "test" ) );
        CHECK_THROWS( assert_param_in_bounds_simplex( { { 0.4 }, { 0.4 }, { 0.4 } }, "test" ) );
#endif
    }

    //--------------------------------------------------------------------------------------------------------------

    // Surface meshes connect the corners of a facet, for all cells and interpolation orders.
    TEST_CASE( "MTK geometric facet maps contain the corners", "[MTK],[geometric_facet_map]" )
    {
        // Geometry, order, number of facets, number of corners of the cell and of one facet
        const auto [ tGeometry, tOrder, tNumFacets, tNumCellCorners, tNumFacetCorners ] =
                GENERATE( table< Geometry_Type, Interpolation_Order, uint, moris_index, uint >( {
                        { Geometry_Type::TRI, Interpolation_Order::LINEAR, 3, 3, 2 },
                        { Geometry_Type::TRI, Interpolation_Order::QUADRATIC, 3, 3, 2 },
                        { Geometry_Type::QUAD, Interpolation_Order::LINEAR, 4, 4, 2 },
                        { Geometry_Type::QUAD, Interpolation_Order::SERENDIPITY, 4, 4, 2 },
                        { Geometry_Type::QUAD, Interpolation_Order::QUADRATIC, 4, 4, 2 },
                        { Geometry_Type::QUAD, Interpolation_Order::CUBIC, 4, 4, 2 },
                        { Geometry_Type::TET, Interpolation_Order::LINEAR, 4, 4, 3 },
                        { Geometry_Type::TET, Interpolation_Order::QUADRATIC, 4, 4, 3 },
                        { Geometry_Type::HEX, Interpolation_Order::LINEAR, 6, 8, 4 },
                        { Geometry_Type::HEX, Interpolation_Order::SERENDIPITY, 6, 8, 4 },
                        { Geometry_Type::HEX, Interpolation_Order::QUADRATIC, 6, 8, 4 },
                        { Geometry_Type::HEX, Interpolation_Order::CUBIC, 6, 8, 4 },
                } ) );
        CAPTURE( static_cast< uint >( tGeometry ), static_cast< uint >( tOrder ) );

        Cell_Info_Factory tFactory;
        const auto        tInfo = tFactory.create_cell_info_sp( tGeometry, tOrder );

        for ( uint iFacet = 0; iFacet < tNumFacets; iFacet++ )
        {
            CAPTURE( iFacet );
            const Matrix< IndexMat > tAllNodes = tInfo->get_node_to_facet_map( iFacet );
            const Matrix< IndexMat > tCorners  = tInfo->get_geometric_node_to_facet_map( iFacet );
            REQUIRE( tCorners.numel() == tNumFacetCorners );

            // The corners come first in the full map. Higher-order hexahedra start at another corner in
            // the geometric map, but the orientation, and with it the facet normal, must be the same.
            uint tShift = 0;
            while ( tShift < tNumFacetCorners and tAllNodes( tShift ) != tCorners( 0 ) )
            {
                tShift++;
            }
            REQUIRE( tShift < tNumFacetCorners );
            if ( tGeometry != Geometry_Type::HEX )
            {
                CHECK( tShift == 0 );
            }

            for ( uint iCorner = 0; iCorner < tNumFacetCorners; iCorner++ )
            {
                CHECK( tCorners( iCorner ) < tNumCellCorners );
                CHECK( tCorners( iCorner ) == tAllNodes( ( iCorner + tShift ) % tNumFacetCorners ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // A tetrahedral integration cell on the lower face of a hexahedron, whose
    // parametric coordinates are negative.
    TEST_CASE( "MTK contact source points in a hexahedron", "[MTK],[contact_hex_parent]" )
    {
        if ( par_size() == 1 )
        {
            auto             tHexInfo = std::make_shared< Cell_Info_Hex8 >();
            auto             tTetInfo = std::make_shared< Cell_Info_Tet4 >();
            Matrix< DDRMat > tParametric;
            tHexInfo->get_loc_coords_of_cell( tParametric );

            Surface_Test_Mesh tMesh;
            tMesh.mFixtureCoordinates = trans( tParametric );

            Vector< Vertex_Proxy > tVertices( 8 );
            Vector< Vertex* >      tHexVertices( 8 );
            for ( uint i = 0; i < 8; ++i )
            {
                tVertices( i ).mVertexId    = i + 1;
                tVertices( i ).mVertexInd   = i;
                tVertices( i ).mVertexCoord = tParametric.get_row( i );
                tHexVertices( i )           = &tVertices( i );
            }

            // Nodes 0, 1, 2 and 4 of the hexahedron; side 3 is the lower face
            const Vector< uint >    tTetNodes = { 0, 1, 2, 4 };
            Vector< Vertex* >       tTetVertices( 4 );
            Vector< const Vertex* > tClusterVertices( 4 );
            Matrix< DDRMat >        tClusterParametric( 4, 3 );
            for ( uint i = 0; i < 4; ++i )
            {
                tTetVertices( i )               = &tVertices( tTetNodes( i ) );
                tClusterVertices( i )           = &tVertices( tTetNodes( i ) );
                tClusterParametric.get_row( i ) = tParametric.get_row( tTetNodes( i ) );
            }

            Cell_ISC                  tHex( 1, 0, 0, tHexInfo, tHexVertices );
            Cell_ISC                  tTet( 2, 1, 0, tTetInfo, tTetVertices );
            Side_Cluster_ISC          tCluster( false, &tHex, { &tTet }, { { 3 } }, tClusterVertices, tClusterParametric );
            Vector< const Cluster* >  tClusters = { &tCluster };
            Side_Set                  tSideSet( "contact", tClusters, { { 0 } }, 3 );
            Vector< const Side_Set* > tSideSets = { &tSideSet };

            const Source_Point_Mapper tMapper( &tMesh, tSideSets, { { 0, 0 } } );
            const MappingResult       tResult = tMapper.map( 0, { { 0.25 }, { 0.5 } }, -1.0, 1.0 );

            const Matrix< DDRMat > tNormal = { { 0.0 }, { 0.0 }, { -1.0 } };
            CHECK( norm( tResult.mNormalsNonlinear.get_column( 0 ) - tNormal ) < 1e-12 );
            CHECK( tResult.mSourcePhysicalCoordinateNonlinear( 2, 0 ) == Approx( -1.0 ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

#if MORIS_HAVE_ARBORX
    // Points and normals of the straight facet differ from those of the curved one. The box search must use the
    // latter, as the exact ray intersection does.
    TEST_CASE( "MTK contact box search uses the curved source geometry", "[MTK],[contact_box_search]" )
    {
        const uint tDim = GENERATE( 2u, 3u );
        CAPTURE( tDim );

        // Target facet in the plane where the last coordinate is zero
        const Surface_Mesh tTarget =
                tDim == 2 ? Surface_Mesh( { { 0.0, 1.0 }, { 0.0, 0.0 } }, { { 0, 1 } }, 1.0e-8 )
                          : Surface_Mesh( { { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 }, { 0.0, 0.0, 0.0 } }, { { 0, 1, 2 } }, 1.0e-8 );
        Vector< std::pair< moris_index, Surface_Mesh > > tTargets;
        tTargets.push_back( { 0, tTarget } );

        // One ray hits the facet; the others start beside it or run parallel to it
        Matrix< DDRMat > tHitOrigin( tDim, 1, 0.25 );
        tHitOrigin( tDim - 1 )       = 1.0;
        Matrix< DDRMat > tMissOrigin = tHitOrigin;
        tMissOrigin( 0 )             = 100.0;

        Matrix< DDRMat > tHitNormal( tDim, 1, 0.0 );
        tHitNormal( tDim - 1 ) = -1.0;
        Matrix< DDRMat > tMissNormal( tDim, 1, 0.0 );
        tMissNormal( 0 ) = 1.0;

        const auto tFindsFacet = [ & ]( const Matrix< DDRMat >& aCurvedOrigin, const Matrix< DDRMat >& aCurvedNormal, const Matrix< DDRMat >& aStraightOrigin, const Matrix< DDRMat >& aStraightNormal ) {
            MappingResult tRays( 1, tDim, 1 );
            tRays.mSourceCellIndex( 0 ) = 999;
            tRays.mSourcePhysicalCoordinateNonlinear.set_column( 0, aCurvedOrigin );
            tRays.mNormalsNonlinear.set_column( 0, aCurvedNormal );
            tRays.mSourcePhysicalCoordinate.set_column( 0, aStraightOrigin );
            tRays.mNormals.set_column( 0, aStraightNormal );
            return !arborx::map_rays_to_boxes( tRays, tTargets ).empty();
        };

        CHECK( tFindsFacet( tHitOrigin, tHitNormal, tMissOrigin, tHitNormal ) );
        CHECK( tFindsFacet( tHitOrigin, tHitNormal, tHitOrigin, tMissNormal ) );
        CHECK_FALSE( tFindsFacet( tMissOrigin, tHitNormal, tHitOrigin, tHitNormal ) );
        CHECK_FALSE( tFindsFacet( tHitOrigin, tMissNormal, tHitOrigin, tHitNormal ) );
    }
#endif

    //--------------------------------------------------------------------------------------------------------------

    // Regions must not depend on the size of the facets relative to the unit of length.
    TEST_CASE( "MTK raycast finds small facets", "[MTK],[raycast_scale]" )
    {
        const real tScale = GENERATE( 1.0e-5, 1.0, 1.0e3 );
        CAPTURE( tScale );

        const Surface_Mesh tTriangle(
                tScale * Matrix< DDRMat >{ { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } },
                { { 0, 1 }, { 1, 2 }, { 2, 0 } },
                1.0e-8 );
        CHECK( tTriangle.get_region_from_raycast( tScale * Matrix< DDRMat >{ { 0.3 }, { 0.3 } } ) == Mesh_Region::INSIDE );
        CHECK( tTriangle.get_region_from_raycast( tScale * Matrix< DDRMat >{ { -0.3 }, { 0.6 } } ) == Mesh_Region::OUTSIDE );

        const Surface_Mesh tTetrahedron(
                tScale * Matrix< DDRMat >{ { 0.0, 1.0, 0.0, 0.0 }, { 0.0, 0.0, 1.0, 0.0 }, { 0.0, 0.0, 0.0, 1.0 } },
                { { 0, 2, 1 }, { 0, 1, 3 }, { 1, 2, 3 }, { 0, 3, 2 } },
                1.0e-8 );
        CHECK( tTetrahedron.get_region_from_raycast( tScale * Matrix< DDRMat >{ { 0.2 }, { 0.2 }, { 0.3 } } ) == Mesh_Region::INSIDE );
        CHECK( tTetrahedron.get_region_from_raycast( tScale * Matrix< DDRMat >{ { -0.3 }, { 0.5 }, { 0.9 } } ) == Mesh_Region::OUTSIDE );

        // The direction's length only scales the distance
        bool       tWarning = false;
        const auto tHits    = tTriangle.cast_single_ray( tScale * Matrix< DDRMat >{ { -1.0 }, { 0.25 } }, tScale * Matrix< DDRMat >{ { 2.0 }, { 0.0 } }, tWarning );
        REQUIRE( tHits.size() == 2 );
        CHECK( tHits( 0 ).second == Approx( 0.5 ) );
        CHECK( tHits( 1 ).second == Approx( 0.875 ) );

        // A parallel ray at a visible distance misses the edge it is parallel to
        const auto tMiss = tTriangle.cast_single_ray( tScale * Matrix< DDRMat >{ { -1.0 }, { -0.01 } }, tScale * Matrix< DDRMat >{ { 2.0 }, { 0.0 } }, tWarning );
        CHECK( tMiss.size() == 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    // A ray that touches a corner from outside hits both adjacent edges at the same
    // point. These hits are merged, so the ray cannot decide the region.
    TEST_CASE( "MTK raycast warns about rays through vertices", "[MTK],[raycast_vertex]" )
    {
        const Surface_Mesh tDiamond(
                { { 1.0, 0.0, -1.0, 0.0 }, { 0.0, 1.0, 0.0, -1.0 } },
                { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } },
                1.0e-8 );

        bool                   tWarning = false;
        const Matrix< DDRMat > tOrigin  = { { -2.0 }, { 1.0 } };
        tDiamond.cast_single_ray( tOrigin, { { 1.0 }, { 0.0 } }, tWarning, false );
        CHECK( tWarning );
        CHECK( tDiamond.get_region_from_raycast( tOrigin ) == Mesh_Region::OUTSIDE );

        // The region query starts with this fixed direction
        const Matrix< DDRMat > tDirection = { { 0.6398 }, { -0.4472 } };
        Matrix< DDRMat >       tPoints    = { { 0.0 }, { 1.0 } };
        tPoints                           = tPoints - 2.0 * tDirection;
        const Surface_Mesh tNeedle(
                { { 0.0, -0.5, -0.4 }, { 1.0, 0.0, -0.1 } },
                { { 0, 1 }, { 1, 2 }, { 2, 0 } },
                1.0e-8 );
        CHECK( tNeedle.get_region_from_raycast( tPoints ) == Mesh_Region::OUTSIDE );
        CHECK( tNeedle.batch_get_region_from_raycast( tPoints )( 0 ) == Mesh_Region::OUTSIDE );

        // A ray along an edge is just as ambiguous
        const Surface_Mesh tSquare(
                { { 0.0, 1.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0, 1.0 } },
                { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } },
                1.0e-8 );
        tSquare.cast_single_ray( { { -1.0 }, { 0.0 } }, { { 1.0 }, { 0.0 } }, tWarning, false );
        CHECK( tWarning );

        // A regular hit does not raise a warning
        const auto tHits = tSquare.cast_single_ray( { { -1.0 }, { 0.5 } }, { { 1.0 }, { 0.0 } }, tWarning, false );
        CHECK_FALSE( tWarning );
        CHECK( tHits.size() == 2 );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK batch of rays without any hit", "[MTK],[raycast_miss]" )
    {
        const Surface_Mesh tSquare(
                { { 0.0, 1.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0, 1.0 } },
                { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } },
                1.0e-8 );

        // Different numbers of directions per origin, none of which reach the square
        Matrix< DDRMat >           tOrigins    = { { 5.0, -5.0 }, { 5.0, -5.0 } };
        Vector< Matrix< DDRMat > > tDirections = { { { 1.0, 0.0 }, { 0.0, 1.0 } }, { { -1.0 }, { 0.0 } } };
        Vector< Vector< bool > >   tWarnings;

        const bool tIgnoreWarnings = GENERATE( true, false );
        const auto tHits           = tSquare.cast_batch_of_rays( tOrigins, tDirections, tWarnings, tIgnoreWarnings );
        REQUIRE( tHits.size() == 2 );
        REQUIRE( tHits( 0 ).size() == 2 );
        REQUIRE( tHits( 1 ).size() == 1 );
        CHECK( tHits( 0 )( 0 ).size() == 0 );
        CHECK( tHits( 0 )( 1 ).size() == 0 );
        CHECK( tHits( 1 )( 0 ).size() == 0 );
        if ( not tIgnoreWarnings )
        {
            REQUIRE( tWarnings.size() == 2 );
            CHECK_FALSE( tWarnings( 0 )( 0 ) );
            CHECK_FALSE( tWarnings( 0 )( 1 ) );
            CHECK_FALSE( tWarnings( 1 )( 0 ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::mtk
