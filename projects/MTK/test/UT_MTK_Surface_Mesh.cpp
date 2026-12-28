/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 */

#include "catch.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Cell_ISC.hpp"
#include "cl_MTK_Cell_Info_Quad4.hpp"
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

namespace moris::mtk
{
    class Surface_Test_Mesh : public Integration_Mesh_DataBase_IG
    {
      public:
        Matrix< DDRMat > mFixtureCoordinates;

        uint get_spatial_dim() const override
        {
            return 2;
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
}    // namespace moris::mtk
