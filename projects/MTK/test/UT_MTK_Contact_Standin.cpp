/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * UT_MTK_Contact_Standin.cpp
 *
 */

#include "catch.hpp"

#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Cell_Cluster_DataBase.hpp"
#include "cl_MTK_Cell_DataBase.hpp"
#include "cl_MTK_Cell_ISC.hpp"
#include "cl_MTK_Cell_Info_Quad4.hpp"
#include "cl_MTK_Mesh_DataBase_IG.hpp"
#include "cl_MTK_Side_Cluster_DataBase.hpp"
#include "cl_MTK_Side_Cluster_ISC_Impl.hpp"
#include "cl_MTK_Set_Communicator.hpp"
#include "cl_MTK_Side_Set.hpp"
#include "cl_MTK_Standin_Side_Cluster.hpp"
#include "cl_MTK_Standin_Supply.hpp"
#include "cl_MTK_Vertex_DataBase.hpp"
#include "cl_MTK_Vertex_Proxy.hpp"

#if MORIS_HAVE_ARBORX
#include "cl_MTK_QuadraturePointMapper_Ray_ArborX.hpp"
#include "fn_MTK_Integration_Surface_Mesh_Factory.hpp"
#include "fn_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#endif

#include <limits>
#include <memory>
#include <tuple>
#include <vector>

namespace moris::mtk
{
    namespace
    {
        /// Bundle for the lower edge of a triangle in a bilinear interpolation cell of size 2 x 2.
        Standin_Bundle create_bundle()
        {
            Standin_Bundle tBundle;
            tBundle.mOwnerRank          = 1;
            tBundle.mRequesterRank      = 0;
            tBundle.mMeshIndex          = 2;
            tBundle.mOwnerFacetIndex    = 7;
            tBundle.mPrimaryCellId      = 100;
            tBundle.mIpCellId           = 200;
            tBundle.mSideOrdinal        = 0;
            tBundle.mPrimaryGeometry    = static_cast< sint >( Geometry_Type::TRI );
            tBundle.mIpGeometry         = static_cast< sint >( Geometry_Type::QUAD );
            tBundle.mIpOrder            = static_cast< sint >( Interpolation_Order::LINEAR );
            tBundle.mDim                = 2;
            tBundle.mNumCellVertices    = 3;
            tBundle.mNumFacetVertices   = 2;
            tBundle.mNumIpVertices      = 4;
            tBundle.mDisplacementRows   = 4;
            tBundle.mDisplacementCols   = 2;
            tBundle.mClusterCellMeasure = 1.5;
            tBundle.mClusterSideMeasure = 2.5;
            tBundle.mCellVertexIds      = { 10, 11, 12 };
            tBundle.mCellCoords         = { 0.0, 0.0, 2.0, 0.0, 0.0, 1.0 };
            tBundle.mFacetLocalCoords   = { -0.7, -0.4, 0.3, -0.4 };
            tBundle.mFacetCoords        = { 0.0, 0.5, 2.0, 0.6 };
            tBundle.mIpVertexIds        = { 20, 21, 22, 23 };
            tBundle.mIpVertexCoords     = { 0.0, 0.0, 2.0, 0.0, 2.0, 2.0, 0.0, 2.0 };
            tBundle.mIpDisplacements    = { 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08 };
            return tBundle;
        }
    }    // namespace

    //----------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK contact bundle keeps its data in a communication buffer", "[MTK],[contact_standin]" )
    {
        // two bundles in one buffer, the second with other values
        const Standin_Bundle tFirst   = create_bundle();
        Standin_Bundle       tSecond  = create_bundle();
        tSecond.mOwnerFacetIndex      = 8;
        tSecond.mIpDisplacements( 7 ) = 0.5;

        Vector< real > tBuffer = tFirst.pack();
        tBuffer.append( tSecond.pack() );

        size_t               tPosition      = 0;
        const Standin_Bundle tFirstUnpacked = Standin_Bundle::unpack( tBuffer, tPosition );
        CHECK( tPosition == tBuffer.size() / 2 );
        const Standin_Bundle tSecondUnpacked = Standin_Bundle::unpack( tBuffer, tPosition );
        CHECK( tPosition == tBuffer.size() );

        // packing the unpacked bundles gives the same buffer
        Vector< real > tRepacked = tFirstUnpacked.pack();
        tRepacked.append( tSecondUnpacked.pack() );
        REQUIRE( tRepacked.size() == tBuffer.size() );
        for ( uint iEntry = 0; iEntry < tBuffer.size(); ++iEntry )
        {
            CHECK( tRepacked( iEntry ) == tBuffer( iEntry ) );
        }

        CHECK( tFirstUnpacked.mOwnerRank == 1 );
        CHECK( tFirstUnpacked.mPrimaryCellId == 100 );
        CHECK( tFirstUnpacked.mClusterSideMeasure == 2.5 );
        CHECK( tSecondUnpacked.mOwnerFacetIndex == 8 );
        CHECK( tSecondUnpacked.mIpDisplacements( 7 ) == 0.5 );
    }

    //----------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK contact bundle rejects malformed data", "[MTK],[contact_standin]" )
    {
        Standin_Bundle tBundle   = create_bundle();
        Vector< real > tBuffer   = tBundle.pack();
        size_t         tPosition = 0;

        SECTION( "Truncated header" )
        {
            tBuffer.resize( 5 );
            CHECK_THROWS( Standin_Bundle::unpack( tBuffer, tPosition ) );
        }
        SECTION( "Truncated data" )
        {
            tBuffer.pop_back();
            CHECK_THROWS( Standin_Bundle::unpack( tBuffer, tPosition ) );
        }
        SECTION( "Fractional integer" )
        {
            tBuffer( 0 ) = 0.5;
            CHECK_THROWS( Standin_Bundle::unpack( tBuffer, tPosition ) );
        }
        SECTION( "Not a number" )
        {
            tBuffer( 0 ) = std::numeric_limits< real >::quiet_NaN();
            CHECK_THROWS( Standin_Bundle::unpack( tBuffer, tPosition ) );
        }
        SECTION( "Sizes that do not match the metadata" )
        {
            tBundle.mFacetCoords.pop_back();
            CHECK_THROWS( tBundle.pack() );
        }
    }

    //----------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK contact stand-in represents a facet of another rank", "[MTK],[contact_standin]" )
    {
        Standin_Bundle       tBundle = create_bundle();
        Standin_Side_Cluster tCluster( tBundle, 30, 40 );

        // identity
        const Cell &tCell = *tCluster.get_primary_cells_in_cluster()( 0 );
        CHECK( tCluster.get_num_primary_cells() == 1 );
        CHECK( tCell.get_id() == 100 );
        CHECK( tCell.get_index() == 30 );
        CHECK( tCell.get_owner() == 1 );
        CHECK( tCell.get_number_of_vertices() == 3 );
        CHECK( tCluster.get_interpolation_cell().get_id() == 200 );
        CHECK( tCluster.get_interpolation_cell().get_index() == 40 );
        CHECK( tCluster.get_interpolation_cell().get_vertex_coords()( 2, 1 ) == 2.0 );

        // facet
        REQUIRE( tCluster.get_vertices_in_cluster().size() == 2 );
        CHECK( tCluster.get_vertices_in_cluster()( 1 )->get_id() == 11 );
        CHECK( tCluster.get_cell_local_coords_on_side_wrt_interp_cell( 0 )( 1, 0 ) == 0.3 );
        CHECK( tCluster.get_vertex_local_coordinate_wrt_interp_cell( tCluster.get_vertices_in_cluster()( 1 ) )( 0 ) == 0.3 );
        CHECK( tCluster.get_facet_coordinates()( 1, 1 ) == 0.6 );
        CHECK( tCluster.get_ip_displacements()( 3, 0 ) == 0.07 );

        // measures of the owner's cluster; there are no derivatives
        CHECK( tCluster.compute_cluster_cell_measure() == 1.5 );
        CHECK( tCluster.compute_cluster_cell_side_measure() == 2.5 );
        CHECK_THROWS( tCluster.compute_cluster_cell_measure( Primary_Void::VOID ) );
        CHECK_THROWS( tCluster.compute_cluster_cell_side_measure_derivative( { { 0.0, 0.0 } }, 0 ) );

        // a later remap changes the deformation
        tBundle.mFacetCoords( 3 )     = 0.7;
        tBundle.mIpDisplacements( 6 ) = 0.17;
        tCluster.refresh( tBundle );
        CHECK( tCluster.get_facet_coordinates()( 1, 1 ) == 0.7 );
        CHECK( tCluster.get_ip_displacements()( 3, 0 ) == 0.17 );

        // but not the facet
        tBundle.mOwnerFacetIndex = 8;
        CHECK_THROWS( tCluster.refresh( tBundle ) );
    }

    //----------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK contact exchange without requests", "[MTK],[contact_standin]" )
    {
        CHECK( Contact_Standin_Supply::exchange( {}, {} ).size() == 0 );
    }

    //----------------------------------------------------------------------------------------------------

#if MORIS_HAVE_ARBORX
    namespace
    {
        class Contact_Test_Mesh : public Integration_Mesh_DataBase_IG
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

        //------------------------------------------------------------------------------------------------

        /// Unit squares, each of which forms a trivial side cluster on one of its edges.
        class Contact_Squares
        {
          public:
            /// @param aSquares x and y coordinate of the lower left corner and the side ordinal of the surface
            Contact_Squares( Contact_Test_Mesh &aMesh, const std::vector< std::tuple< real, real, moris_index > > &aSquares )
                    : mVertices( 4 * aSquares.size() )
            {
                const Matrix< DDRMat > tCorners = { { 0.0, 0.0 }, { 1.0, 0.0 }, { 1.0, 1.0 }, { 0.0, 1.0 } };

                auto             tInfo = std::make_shared< Cell_Info_Quad4 >();
                Matrix< DDRMat > tParametric;
                tInfo->get_loc_coords_of_cell( tParametric );

                aMesh.mFixtureCoordinates.set_size( 2, mVertices.size() );
                for ( uint iSquare = 0; iSquare < aSquares.size(); ++iSquare )
                {
                    const auto &[ tX, tY, tSide ] = aSquares[ iSquare ];

                    Vector< Vertex * >       tPointers;
                    Vector< Vertex const * > tClusterVertices;
                    for ( uint iCorner = 0; iCorner < 4; ++iCorner )
                    {
                        const uint    tIndex  = 4 * iSquare + iCorner;
                        Vertex_Proxy &tVertex = mVertices( tIndex );
                        tVertex.mVertexId     = 1000 * par_rank() + tIndex + 1;
                        tVertex.mVertexInd    = tIndex;
                        tVertex.mVertexCoord  = { { tX + tCorners( iCorner, 0 ), tY + tCorners( iCorner, 1 ) } };

                        aMesh.mFixtureCoordinates( 0, tIndex ) = tVertex.mVertexCoord( 0 );
                        aMesh.mFixtureCoordinates( 1, tIndex ) = tVertex.mVertexCoord( 1 );
                        tPointers.push_back( &tVertex );
                        tClusterVertices.push_back( &tVertex );
                    }

                    const Matrix< IndexMat > tSides( 1, 1, tSide );
                    mCells.emplace_back( std::make_unique< Cell_ISC >( 1000 * par_rank() + iSquare + 1, iSquare, par_rank(), tInfo, tPointers ) );
                    mClusters.emplace_back( std::make_unique< Side_Cluster_ISC >(
                            true, mCells( iSquare ).get(), Vector< Cell const * >{ mCells( iSquare ).get() }, tSides, tClusterVertices, tParametric ) );
                }
            }

            Cluster const *get_cluster( uint aSquare ) const { return mClusters( aSquare ).get(); }

          private:
            Vector< Vertex_Proxy >                        mVertices;
            Vector< std::unique_ptr< Cell_ISC > >         mCells;
            Vector< std::unique_ptr< Side_Cluster_ISC > > mClusters;
        };
    }    // namespace

    //----------------------------------------------------------------------------------------------------

    // Every rank has a lower square at x = 10 * rank and an upper square above the lower square of the next
    // rank. The lower edges of the upper squares are the source, the upper edges of the lower ones the target.
    TEST_CASE( "MTK contact points are mapped onto facets of other ranks", "[MTK],[contact_standin],[contact_distributed]" )
    {
        const moris_index tNextRank     = ( par_rank() + 1 ) % par_size();
        const bool        tHasTarget    = GENERATE( true, false ) || par_rank() == 0;
        const bool        tHasRemoteHit = par_size() > 1;
        CAPTURE( par_rank(), tHasTarget );

        Contact_Test_Mesh     tMesh;
        const Contact_Squares tSquares( tMesh, { { 10.0 * tNextRank, 1.25, 0 }, { 10.0 * par_rank(), 0.0, 2 } } );

        // in the second run, only the first rank has a target
        Vector< Cluster const * > tSourceClusters = { tSquares.get_cluster( 0 ) };
        Vector< Cluster const * > tTargetClusters;
        if ( tHasTarget )
        {
            tTargetClusters.push_back( tSquares.get_cluster( 1 ) );
        }
        Side_Set tSource( "source", tSourceClusters, { { 0 } }, 2 );
        Side_Set tTarget( "target", tTargetClusters, { { 0 } }, 2 );

        // ranks without a target get its cell types from the others
        Vector< Side_Set * >   tSetsToCommunicate = { &tSource, &tTarget };
        const Set_Communicator tCommunicator( tSetsToCommunicate );

        Vector< Side_Set const * > tSideSets = { &tSource, &tTarget };

        QuadraturePointMapper_ArborX tMapper( &tMesh, tSideSets, { { 0, 1 } } );

        // whether the next rank has a target
        Matrix< DDSMat > tTargets;
        allgather_scalar< DDSMat >( tHasTarget ? 1 : 0, tTargets );
        const bool tIsMapped = tTargets( tNextRank ) == 1;

        // The displacement of the target depends on its rank; it changes between the two remaps.
        for ( const real tScale : { 0.0, 0.01 } )
        {
            const Matrix< DDRMat > tNoDisplacement( 4, 2, 0.0 );
            Matrix< DDRMat >       tDisplacement( 4, 2, 0.0 );
            for ( uint iNode = 0; iNode < 4; ++iNode )
            {
                tDisplacement( iNode, 1 ) = tScale * ( par_rank() + 1 );
            }
            tMapper.update_ip_element_displacements( { { 0, tNoDisplacement }, { 1, tDisplacement } } );

            const MappingResult tResult = tMapper.map( 0, { { -0.5, 0.25 } }, -1.0, 1.0 );
            REQUIRE( tResult.mTargetClusterIndex.size() == 2 );

            const real tGap = 0.25 - tScale * ( tNextRank + 1 );
            for ( uint iPoint = 0; iPoint < 2; ++iPoint )
            {
                if ( !tIsMapped )
                {
                    CHECK( tResult.mTargetClusterIndex( iPoint ) == gNoIndex );
                    continue;
                }

                // position on the target; its edge runs in the opposite direction
                CHECK( tResult.mTargetSideSetIndices( iPoint ) == 1 );
                CHECK( tResult.mSignedDistance( iPoint ) == Approx( tGap ) );
                CHECK( tResult.mTargetPhysicalCoordinate( 0, iPoint ) == Approx( tResult.mSourcePhysicalCoordinateNonlinear( 0, iPoint ) ) );
                CHECK( tResult.mTargetPhysicalCoordinate( 1, iPoint ) == Approx( 1.25 - tGap ) );
                CHECK( tResult.mTargetParametricCoordinate( 0, iPoint ) == Approx( iPoint == 0 ? 0.5 : -0.25 ) );

                // the cluster represents the facet of the next rank
                const moris_index tClusterIndex = tResult.mTargetClusterIndex( iPoint );
                CHECK( tMapper.is_remote_cluster( 1, tClusterIndex ) == tHasRemoteHit );

                Cluster const *tCluster = tMapper.get_cluster( 1, tClusterIndex );
                REQUIRE( tCluster != nullptr );
                CHECK( tCluster->get_primary_cells_in_cluster()( 0 )->get_id() == 1000 * tNextRank + 2 );
                CHECK( tCluster->get_primary_cells_in_cluster()( 0 )->get_owner() == tNextRank );
                CHECK( tCluster->compute_cluster_cell_side_measure() == Approx( 1.0 ) );
                CHECK( tCluster->compute_cluster_cell_measure() == Approx( 1.0 ) );
            }
        }
    }

    //----------------------------------------------------------------------------------------------------

    TEST_CASE( "MTK contact exchange with uneven requests", "[MTK],[contact_standin],[contact_distributed]" )
    {
        // two squares per rank, whose upper edges form the surface
        Contact_Test_Mesh     tMesh;
        const real            tOffset = 10.0 * par_rank();
        const Contact_Squares tSquares( tMesh, { { tOffset, 0.0, 2 }, { tOffset + 1.0, 0.0, 2 } } );

        const Side_Set             tSideSet( "surface", { tSquares.get_cluster( 0 ), tSquares.get_cluster( 1 ) }, { { 0 } }, 2 );
        Vector< Side_Set const * > tSideSets = { &tSideSet };

        Vector< Integration_Surface_Mesh > tSurfaceMeshes;
        tSurfaceMeshes.push_back( Integration_Surface_Mesh( Integration_Surface_Mesh_Data( &tMesh, tSideSets ) ) );

        // request both facets of a rank
        Vector< Standin_Bundle > tRequests;
        const auto               tRequestFacets = [ & ]( moris_index aOwnerRank ) {
            for ( const moris_index iFacet : { 0, 1 } )
            {
                Standin_Bundle tRequest;
                tRequest.mOwnerRank       = aOwnerRank;
                tRequest.mRequesterRank   = par_rank();
                tRequest.mMeshIndex       = 0;
                tRequest.mOwnerFacetIndex = iFacet;
                tRequests.push_back( tRequest );
            }
        };

        // the exchange is collective, so it must also complete on ranks without requests
        moris_index tOwnerRank = gNoIndex;
        SECTION( "No rank requests facets" )
        {
        }
        SECTION( "Only the first rank requests facets" )
        {
            tOwnerRank = par_size() - 1;
            if ( par_rank() == 0 )
            {
                tRequestFacets( tOwnerRank );
            }
        }
        SECTION( "Every rank requests its own facets" )
        {
            tOwnerRank = par_rank();
            tRequestFacets( tOwnerRank );
        }

        const Vector< Standin_Bundle > tBundles = Contact_Standin_Supply::exchange( tRequests, tSurfaceMeshes );

        REQUIRE( tBundles.size() == tRequests.size() );
        for ( uint iBundle = 0; iBundle < tBundles.size(); ++iBundle )
        {
            Standin_Bundle const &tBundle = tBundles( iBundle );
            CHECK( tBundle.mOwnerRank == tOwnerRank );
            CHECK( tBundle.mRequesterRank == par_rank() );
            CHECK( tBundle.mOwnerFacetIndex == static_cast< moris_index >( iBundle ) );
            CHECK( tBundle.mPrimaryCellId == static_cast< moris_id >( 1000 * tOwnerRank + iBundle + 1 ) );
            CHECK( tBundle.mClusterSideMeasure == Approx( 1.0 ) );
        }
    }

    //----------------------------------------------------------------------------------------------------

    // The first rank searches in the direction of its own domain boundary. The target belongs to a rank that is
    // adjacent or diagonal to it, and is either close to the boundary or deep inside of the other domain.
    TEST_CASE( "MTK contact search finds facets of adjacent and diagonal ranks", "[MTK],[contact_standin],[contact_distributed]" )
    {
        struct Search_Case
        {
            moris_index mTargetRank;
            real        mTargetX;    // lower left corner of the target, whose lower edge is the surface
            real        mTargetY;
            real        mOriginX;
            real        mOriginY;
            real        mDirectionX;
            real        mDirectionY;
        };

        // the rays hit the lower edge at its center
        const auto tCase = GENERATE(
                Search_Case{ 1, 0.0, 2.25, 0.5, 1.75, 0.0, 1.0 },    // adjacent, close
                Search_Case{ 1, 0.0, 6.0, 0.5, 0.5, 0.0, 1.0 },      // adjacent, far
                Search_Case{ 3, 3.75, 4.25, 3.5, 3.5, 1.0, 1.0 },    // diagonal, close
                Search_Case{ 3, 6.0, 6.5, 1.5, 1.5, 1.0, 1.0 } );    // diagonal, far
        if ( par_size() <= tCase.mTargetRank )
        {
            return;
        }
        CAPTURE( par_rank(), tCase.mTargetRank, tCase.mTargetX, tCase.mTargetY );

        // the facets of the other ranks are far away from the ray
        const bool            tHasTarget = par_rank() == tCase.mTargetRank;
        Contact_Test_Mesh     tMesh;
        const Contact_Squares tSquares( tMesh, { { tHasTarget ? tCase.mTargetX : 100.0 + 10.0 * par_rank(), tHasTarget ? tCase.mTargetY : -100.0, 0 } } );

        const Side_Set             tSideSet( "target", { tSquares.get_cluster( 0 ) }, { { 0 } }, 2 );
        Vector< Side_Set const * > tSideSets = { &tSideSet };

        // the mesh index of the target differs from its position in the list
        const moris_index              tMeshIndex = 4;
        const Integration_Surface_Mesh tTargetMesh( Integration_Surface_Mesh_Data( &tMesh, tSideSets ) );

        Vector< std::pair< moris_index, Surface_Mesh const * > > tTargetMeshes;
        tTargetMeshes.push_back( { tMeshIndex, &tTargetMesh } );

        // only the first rank has a point
        MappingResult tPoints( 0, 2, par_rank() == 0 ? 1 : 0 );
        if ( par_rank() == 0 )
        {
            tPoints.mSourcePhysicalCoordinateNonlinear = { { tCase.mOriginX }, { tCase.mOriginY } };
            tPoints.mNormalsNonlinear                  = { { tCase.mDirectionX }, { tCase.mDirectionY } };
            tPoints.mSourceCellIndex( 0 )              = 0;
        }

        const arborx::distributed_cell_locator_map tHits = arborx::map_rays_to_distributed_boxes( tPoints, tTargetMeshes );

        if ( par_rank() != 0 )
        {
            CHECK( tHits.empty() );
            return;
        }

        // exactly one hit: the facet of the target rank
        REQUIRE( tHits.size() == 1 );
        REQUIRE( tHits.count( tCase.mTargetRank ) == 1 );
        const arborx::cell_locator_map &tMeshHits = tHits.at( tCase.mTargetRank );
        REQUIRE( tMeshHits.size() == 1 );
        REQUIRE( tMeshHits.count( tMeshIndex ) == 1 );
        const auto &tFacetHits = tMeshHits.at( tMeshIndex );
        REQUIRE( tFacetHits.size() == 1 );
        REQUIRE( tFacetHits.count( 0 ) == 1 );
        REQUIRE( tFacetHits.at( 0 ).size() == 1 );
        CHECK( tFacetHits.at( 0 )( 0 ) == 0 );
    }
#endif
}    // namespace moris::mtk
