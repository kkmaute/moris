/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 */

#include "cl_Vector.hpp"
#include "catch.hpp"
#ifdef MORIS_HAVE_ARBORX
#include "cl_MTK_Standin_Side_Cluster.hpp"
#include "fn_MTK_Unique_Contact_Support_Clusters.hpp"
#include "cl_MTK_Standin_Supply.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Side_Set.hpp"
#include "cl_MTK_Surface_Mesh.hpp"
#include "cl_MTK_Mesh_DataBase_IG.hpp"
#include "cl_MTK_Vertex_DataBase.hpp"
#include "cl_MTK_Cell_DataBase.hpp"
#include "cl_MTK_Cell_Cluster_DataBase.hpp"
#include "cl_MTK_Side_Cluster_DataBase.hpp"
#include "cl_MTK_Nonconformal_Side_Cluster.hpp"
#include "cl_MTK_PointPairs.hpp"
#include "cl_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#include <ArborX_DistributedTree.hpp>
#include <algorithm>
#include <limits>

namespace moris::mtk
{
    namespace
    {
        Standin_Bundle make_contact_bundle()
        {
            Standin_Bundle tB;
            tB.mOwnerRank          = par_rank();
            tB.mRequesterRank      = par_rank();
            tB.mMeshIndex          = 0;
            tB.mOwnerCellIndex     = 7;    // Deliberately identical owner-local index on every rank.
            tB.mPrimaryCellId      = 100 + par_rank();
            tB.mIpCellId           = 200 + par_rank();
            tB.mIpCellIndex        = 3;
            tB.mSideOrdinal        = 0;
            tB.mDim                = 2;
            tB.mNumCellVerts       = 3;
            tB.mNumFacetVerts      = 2;
            tB.mNumIpVerts         = 4;
            tB.mGeomType           = (int)Geometry_Type::QUAD;
            tB.mPrimGeomType       = (int)Geometry_Type::TRI;
            tB.mInterpOrder        = (int)Interpolation_Order::LINEAR;
            tB.mCellConn           = { 10, 11, 12 };
            tB.mCellCoords         = { 0, 0, 2, 0, 0, 1 };
            tB.mFacetCoords        = { 0, 0, 2, 0 };
            tB.mFacetLocalCoords   = { -0.7, -0.4, 0.3, -0.4 };
            tB.mIpVertexIds        = { 20, 21, 22, 23 };
            tB.mIpVertexCoords     = { 0, 0, 2, 0, 2, 2, 0, 2 };
            tB.mClusterCellMeasure = 1.0;
            tB.mClusterSideMeasure = 2.0;
            tB.mDispRows           = 4;
            tB.mDispCols           = 2;
            tB.mIpDisplacements    = { 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08 };
            return tB;
        }

        void verify_distributed_contact_hit(
                moris_index aTargetRank,
                moris_index aTargetCellId,
                float       aTargetMinX,
                float       aTargetMinY,
                float       aTargetMaxX,
                float       aTargetMaxY,
                float       aRayOriginX,
                float       aRayOriginY,
                float       aRayDirectionX,
                float       aRayDirectionY )
        {
            using ExecutionSpace = Kokkos::DefaultExecutionSpace;
            using MemorySpace    = ExecutionSpace::memory_space;
            ExecutionSpace tExec;

            Kokkos::View< ArborX::Box *, MemorySpace > tBoxes( "contact scenario boxes", 1 );
            Kokkos::View< moris_index *, MemorySpace > tMesh( "contact scenario meshes", 1 );
            Kokkos::View< moris_index *, MemorySpace > tCells( "contact scenario cells", 1 );
            Kokkos::View< moris_index *, MemorySpace > tIds( "contact scenario ids", 1 );

            if ( par_rank() == aTargetRank )
            {
                tBoxes( 0 ) = ArborX::Box{
                    ArborX::Point{ aTargetMinX, aTargetMinY, -1.f },
                    ArborX::Point{ aTargetMaxX, aTargetMaxY, 1.f }
                };
                tIds( 0 ) = aTargetCellId;
            }
            else
            {
                float const tDecoyX = 100.f + 10.f * par_rank();
                tBoxes( 0 )         = ArborX::Box{
                    ArborX::Point{ tDecoyX, -101.f, -1.f },
                    ArborX::Point{ tDecoyX + 1.f, -100.f, 1.f }
                };
                tIds( 0 ) = 1000 + par_rank();
            }
            tMesh( 0 )  = 0;
            tCells( 0 ) = 0;

            arborx::QueryBoxes< MemorySpace > tQueryBoxes{ tBoxes, tMesh, tCells, tIds };

            Kokkos::View< ArborX::Experimental::Ray *, MemorySpace > tRays( "contact scenario rays", 1 );
            Kokkos::View< moris_index *, MemorySpace >               tRayCells( "contact scenario ray cells", 1 );
            tRays( 0 ) = ArborX::Experimental::Ray{
                ArborX::Point{ aRayOriginX, aRayOriginY, 0.f },
                ArborX::Experimental::Vector{ aRayDirectionX, aRayDirectionY, 0.f }
            };
            tRayCells( 0 ) = 0;

            arborx::QueryRays< MemorySpace >                   tQueryRays{ tRays, tRayCells };
            ArborX::DistributedTree< MemorySpace >             tTree( get_comm(), tExec, tQueryBoxes );
            Kokkos::View< arborx::QueryResult *, MemorySpace > tResults( "contact scenario results", 0 );
            Kokkos::View< int *, MemorySpace >                 tOffsets( "contact scenario offsets", 0 );
            tTree.query(
                    tExec,
                    tQueryRays,
                    arborx::IntersectionCallback< MemorySpace >{ tQueryBoxes, tQueryRays, par_rank() },
                    tResults,
                    tOffsets );

            REQUIRE( tResults.extent( 0 ) == 1 );
            REQUIRE( tResults( 0 ).mOwnerRank == aTargetRank );
            REQUIRE( tResults( 0 ).mGlobalCellIndex == aTargetCellId );

            if ( par_rank() == 0 )
            {
                auto tLeaderBundle           = make_contact_bundle();
                tLeaderBundle.mOwnerRank     = 0;
                tLeaderBundle.mPrimaryCellId = 100;
                Standin_Side_Cluster tLeader( tLeaderBundle );
                tLeader.set_local_indices( 7, 3 );

                auto tFollowerBundle           = make_contact_bundle();
                tFollowerBundle.mOwnerRank     = aTargetRank;
                tFollowerBundle.mPrimaryCellId = aTargetCellId;
                tFollowerBundle.mIpCellId      = 200 + aTargetCellId;
                Standin_Side_Cluster tFollower( tFollowerBundle );
                tFollower.set_local_indices( 7, 3 );

                Matrix< DDRMat >                tLeaderCoordinates( 1, 1, 0.0 );
                Matrix< DDRMat >                tFollowerCoordinates( 1, 1, 0.0 );
                Matrix< DDRMat >                tNormals( 2, 1, 0.0 );
                Vector< real >                  tWeights    = { 1.0 };
                Vector< real >                  tDistances  = { 1.0 };
                Vector< IntegrationPointPairs > tPointPairs = {
                    IntegrationPointPairs(
                            7,
                            tLeaderCoordinates,
                            7,
                            tFollowerCoordinates,
                            tWeights,
                            tDistances,
                            tNormals,
                            tNormals )
                };
                Nonconformal_Side_Cluster tNcss( &tLeader, &tFollower, tPointPairs );
                auto const                tCellPairing = tNcss.get_nonconformal_cell_pairing();

                REQUIRE( tNcss.get_integration_point_pairs().size() == 1 );
                REQUIRE( tNcss.get_integration_point_pairs()( 0 ).get_leader_coordinates().n_cols() == 1 );
                REQUIRE( tNcss.get_integration_point_pairs()( 0 ).get_follower_coordinates().n_cols() == 1 );
                REQUIRE( tCellPairing.size() == 1 );
                REQUIRE( tCellPairing.begin()->first == std::make_pair( 0, 0 ) );
                REQUIRE( tCellPairing.begin()->second == std::make_pair( 0, -1 ) );
                REQUIRE( tLeader.get_primary_cells_in_cluster()( 0 )->get_owner() == 0 );
                REQUIRE( tFollower.get_primary_cells_in_cluster()( 0 )->get_owner() == aTargetRank );
                REQUIRE( tFollower.get_primary_cells_in_cluster()( 0 )->get_id() == aTargetCellId );
            }
        }
    }    // namespace

    TEST_CASE( "Set communicator supplies interpolation metadata to empty ranks", "[contact_standin]" )
    {
        auto                      tBundle = make_contact_bundle();
        Standin_Side_Cluster      tCluster( tBundle );
        Vector< Cluster const * > tClusters;
        if ( par_rank() == 0 )
        {
            tClusters.push_back( &tCluster );
        }
        Side_Set         tSet( "empty_rank_metadata", tClusters, { { 0 } }, 2 );
        Vector< Set * >  tSets = { &tSet };
        Set_Communicator tCommunicator( tSets );
        REQUIRE( tSet.get_interpolation_cell_geometry_type() == Geometry_Type::QUAD );
        REQUIRE( tSet.get_integration_cell_geometry_type() == Geometry_Type::LINE );
        REQUIRE( tSet.get_interpolation_cell_interpolation_order() == Interpolation_Order::LINEAR );
        REQUIRE( tSet.get_integration_cell_interpolation_order() == Interpolation_Order::LINEAR );
    }

    TEST_CASE( "Contact support registration keeps unique IP dependencies", "[contact_standin]" )
    {
        auto                 tBundle = make_contact_bundle();
        Standin_Side_Cluster tFirst( tBundle );
        tFirst.set_local_indices( 100, 200 );

        auto tOtherFacet = tBundle;
        tOtherFacet.mOwnerCellIndex++;
        tOtherFacet.mPrimaryCellId++;
        Standin_Side_Cluster tDuplicate( tOtherFacet );
        tDuplicate.set_local_indices( 101, 201 );

        // Same physical IP cell despite distinct IG cells and proxy IP indices.
        auto tUnique = get_unique_contact_support_clusters( { &tFirst, &tDuplicate, &tFirst } );
        REQUIRE( tUnique.size() == 1 );
        REQUIRE( tUnique( 0 ) == &tFirst );
        REQUIRE( get_unique_contact_support_clusters( {} ).empty() );

        SECTION( "Different IP identity" )
        {
            tOtherFacet.mIpCellId++;
        }
        SECTION( "Different owner" )
        {
            tOtherFacet.mOwnerRank++;
        }
        SECTION( "Different interpolation connectivity" )
        {
            tOtherFacet.mIpVertexIds( 0 ) += 100;
        }
        SECTION( "Different interpolation ordering" )
        {
            std::swap( tOtherFacet.mIpVertexIds( 0 ), tOtherFacet.mIpVertexIds( 1 ) );
        }
        Standin_Side_Cluster tDistinct( tOtherFacet );
        tUnique = get_unique_contact_support_clusters( { &tFirst, &tDistinct } );
        REQUIRE( tUnique.size() == 2 );
        REQUIRE( tUnique( 0 ) == &tFirst );
        REQUIRE( tUnique( 1 ) == &tDistinct );

        // A geometry/displacement refresh preserves support identity.
        auto tUpdated = tBundle;
        tUpdated.mIpDisplacements( 0 ) += 0.1;
        tDuplicate.refresh( tUpdated );
        REQUIRE( get_unique_contact_support_clusters( { &tFirst, &tDuplicate } ).size() == 1 );
    }

    TEST_CASE( "Contact stand-in preserves facet geometry and remapped displacements", "[contact_standin]" )
    {
        auto   tBundle = make_contact_bundle();
        auto   tPacked = tBundle.pack();
        size_t tPos    = 0;
        auto   tCopy   = Standin_Bundle::unpack( tPacked, tPos );
        REQUIRE( tPos == tPacked.size() );
        Standin_Side_Cluster tCluster( tCopy );
        auto                 tLocal = tCluster.get_cell_local_coords_on_side_wrt_interp_cell( 0 );
        REQUIRE( tLocal.n_rows() == 2 );
        REQUIRE( tLocal( 0, 1 ) == Approx( -0.4 ) );
        REQUIRE( tLocal( 1, 0 ) == Approx( 0.3 ) );
        REQUIRE( tCluster.get_cell_coords().n_cols() == 2 );
        REQUIRE( tCluster.get_primary_cells_in_cluster()( 0 )->get_number_of_vertices() == 3 );
        REQUIRE( tCluster.get_vertices_in_cluster().size() == 2 );
        REQUIRE( tCluster.compute_cluster_cell_side_measure() == Approx( 2.0 ) );
        REQUIRE( tCluster.get_ip_displacements()( 3, 1 ) == Approx( 0.08 ) );
        REQUIRE( tCluster.compute_cluster_cell_measure() == Approx( 1.0 ) );
        tCopy.mClusterSideMeasure    = 3.0;
        tCopy.mFacetCoords( 2 )      = 3.0;
        tCopy.mFacetLocalCoords( 2 ) = 0.6;
        tCopy.mIpDisplacements( 7 )  = 0.12;
        tCluster.refresh( tCopy );
        REQUIRE( tCluster.compute_cluster_cell_side_measure() == Approx( 3.0 ) );
        REQUIRE( tCluster.get_cell_local_coords_on_side_wrt_interp_cell( 0 )( 1, 0 ) == Approx( 0.6 ) );
        REQUIRE( tCluster.get_ip_displacements()( 3, 1 ) == Approx( 0.12 ) );
    }
    TEST_CASE( "Contact bundle rejects malformed communication data", "[contact_standin]" )
    {
        auto   tBundle   = make_contact_bundle();
        auto   tPacked   = tBundle.pack();
        size_t tPosition = 0;

        SECTION( "Truncated header" )
        {
            tPacked.resize( 18 );
            REQUIRE_THROWS( Standin_Bundle::unpack( tPacked, tPosition ) );
        }
        SECTION( "Negative dimension" )
        {
            tPacked( 11 ) = -1.0;
            REQUIRE_THROWS( Standin_Bundle::unpack( tPacked, tPosition ) );
        }
        SECTION( "Fractional vertex count" )
        {
            tPacked( 12 ) = 2.5;
            REQUIRE_THROWS( Standin_Bundle::unpack( tPacked, tPosition ) );
        }
        SECTION( "Nonfinite rank" )
        {
            tPacked( 0 ) = std::numeric_limits< double >::quiet_NaN();
            REQUIRE_THROWS( Standin_Bundle::unpack( tPacked, tPosition ) );
        }
        SECTION( "Out-of-range rank" )
        {
            tPacked( 0 ) = std::numeric_limits< double >::max();
            REQUIRE_THROWS( Standin_Bundle::unpack( tPacked, tPosition ) );
        }
        SECTION( "Truncated payload" )
        {
            tPacked.pop_back();
            REQUIRE_THROWS( Standin_Bundle::unpack( tPacked, tPosition ) );
        }
        SECTION( "Inconsistent outgoing dimensions" )
        {
            tBundle.mFacetCoords.pop_back();
            REQUIRE_THROWS( tBundle.pack() );
        }
    }

    TEST_CASE( "Contact stand-in exchange returns owner data through MORIS communication", "[contact_standin]" )
    {
        class Contact_Coordinates : public Integration_Mesh_DataBase_IG
        {
          public:
            uint             get_spatial_dim() const override { return 2; }
            Matrix< DDRMat > get_node_coordinate( moris_index aIndex ) const override
            {
                Matrix< DDRMat > tCoordinates = { { 0.0, 2.0, 0.0 }, { 0.0, 0.0, 1.0 } };
                return tCoordinates.get_column( aIndex );
            }
        } tMesh;

        auto tBundle = make_contact_bundle();
        for ( auto &tDisplacement : tBundle.mIpDisplacements )
        {
            tDisplacement += 0.1 * par_rank();
        }
        Standin_Side_Cluster       tCluster( tBundle );
        Side_Set                   tSet( "contact", { &tCluster }, { { 0 } }, 2 );
        Vector< Side_Set const * > tSideSets = { &tSet };
        Vector< Surface_Mesh >     tSurfaces;
        tSurfaces.push_back( Surface_Mesh( &tMesh, tSideSets ) );
        tSurfaces( 0 ).mIPElementDisplacements[ tBundle.mIpCellIndex ] = tCluster.get_ip_displacements();

        auto tRemoteRequest       = tBundle;
        tRemoteRequest.mOwnerRank = ( par_rank() + 1 ) % par_size();
        auto tReceived            = Contact_Standin_Supply::exchange(
                { tBundle, tRemoteRequest }, tSideSets, tSurfaces );

        REQUIRE( tReceived.size() == 2 );
        uint tSelfCount   = 0;
        uint tRemoteCount = 0;
        for ( auto const &tResponse : tReceived )
        {
            REQUIRE( tResponse.mRequesterRank == par_rank() );
            REQUIRE( tResponse.mPrimaryCellId == 100 + tResponse.mOwnerRank );
            REQUIRE( tResponse.mIpCellId == 200 + tResponse.mOwnerRank );
            REQUIRE( tResponse.mOwnerCellIndex == 7 );
            REQUIRE( std::equal( tResponse.mCellCoords.begin(), tResponse.mCellCoords.end(), tBundle.mCellCoords.begin(), tBundle.mCellCoords.end() ) );
            // Bilinear interpolation at (-0.7,-0.4) and (0.3,-0.4)
            // gives these deformed facet coordinates for the owner's field.
            Vector< real > tExpectedFacet = { 0.0292, 0.0392, 2.0332, 0.0432 };
            REQUIRE( tResponse.mFacetCoords.size() == tExpectedFacet.size() );
            for ( uint tI = 0; tI < tExpectedFacet.size(); ++tI )
            {
                REQUIRE( tResponse.mFacetCoords( tI ) == Approx( tExpectedFacet( tI ) + 0.1 * tResponse.mOwnerRank ) );
            }
            REQUIRE( std::equal( tResponse.mFacetLocalCoords.begin(), tResponse.mFacetLocalCoords.end(), tBundle.mFacetLocalCoords.begin(), tBundle.mFacetLocalCoords.end() ) );
            REQUIRE( std::equal( tResponse.mIpVertexCoords.begin(), tResponse.mIpVertexCoords.end(), tBundle.mIpVertexCoords.begin(), tBundle.mIpVertexCoords.end() ) );
            REQUIRE( tResponse.mIpDisplacements.size() == tBundle.mIpDisplacements.size() );
            for ( uint tI = 0; tI < tResponse.mIpDisplacements.size(); ++tI )
            {
                REQUIRE( tResponse.mIpDisplacements( tI ) == Approx( 0.01 * ( tI + 1 ) + 0.1 * tResponse.mOwnerRank ) );
            }
            REQUIRE( tResponse.mClusterSideMeasure == Approx( 2.0 ) );
            tSelfCount += tResponse.mOwnerRank == par_rank();
            tRemoteCount += tResponse.mOwnerRank == tRemoteRequest.mOwnerRank;
        }
        REQUIRE( tSelfCount == ( par_size() == 1 ? 2u : 1u ) );
        REQUIRE( tRemoteCount == ( par_size() == 1 ? 2u : 1u ) );
    }

    TEST_CASE( "Contact stand-in exchange handles empty and uneven requests", "[contact_standin]" )
    {
        Vector< Side_Set const * > tSideSets;
        Vector< Surface_Mesh >     tSurfaceMeshes;
        Vector< Standin_Bundle >   tRequests;

        SECTION( "No rank requests contact data" )
        {
            REQUIRE( Contact_Standin_Supply::exchange( tRequests, tSideSets, tSurfaceMeshes ).empty() );
        }

        SECTION( "Only one rank sends requests" )
        {
            if ( par_rank() == 0 )
            {
                auto tRequest       = make_contact_bundle();
                tRequest.mOwnerRank = par_size() - 1;
                tRequests.push_back( tRequest );
                tRequest.mOwnerCellIndex = 8;
                tRequests.push_back( tRequest );
            }
            // The owner has no matching side set: responses are empty, but every
            // rank must complete both communication phases without hanging.
            REQUIRE( Contact_Standin_Supply::exchange( tRequests, tSideSets, tSurfaceMeshes ).empty() );
        }

        SECTION( "Same-rank requests are handled locally" )
        {
            tRequests.push_back( make_contact_bundle() );
            REQUIRE( Contact_Standin_Supply::exchange( tRequests, tSideSets, tSurfaceMeshes ).empty() );
        }
    }

    TEST_CASE( "Distributed contact search retains the supplying rank for colliding cell indices", "[contact_standin]" )
    {
        using ExecutionSpace = Kokkos::DefaultExecutionSpace;
        using MemorySpace    = ExecutionSpace::memory_space;
        ExecutionSpace                             tExec;
        Kokkos::View< ArborX::Box *, MemorySpace > tBoxes( "contact boxes", 1 );
        Kokkos::View< moris_index *, MemorySpace > tMesh( "contact meshes", 1 );
        Kokkos::View< moris_index *, MemorySpace > tCells( "contact local cells", 1 );
        Kokkos::View< moris_index *, MemorySpace > tIds( "contact owner cells", 1 );
        float                                      tX = 10.0f * par_rank();
        tBoxes( 0 )                                   = ArborX::Box{ ArborX::Point{ tX, 0.f, -1.f }, ArborX::Point{ tX + 1.f, 1.f, 1.f } };
        tMesh( 0 )                                    = 0;
        tCells( 0 )                                   = 0;
        tIds( 0 )                                     = 7;
        arborx::QueryBoxes< MemorySpace >                        tQueryBoxes{ tBoxes, tMesh, tCells, tIds };
        Kokkos::View< ArborX::Experimental::Ray *, MemorySpace > tRays( "contact rays", 1 );
        Kokkos::View< moris_index *, MemorySpace >               tRayCells( "contact ray cells", 1 );
        int                                                      tExpectedRank = ( par_rank() + 1 ) % par_size();
        tRays( 0 )                                                             = ArborX::Experimental::Ray{
            ArborX::Point{ 10.f * tExpectedRank + 0.5f, 2.f, 0.f },
            ArborX::Experimental::Vector{ 0.f, -1.f, 0.f }
        };
        tRayCells( 0 ) = 0;
        arborx::QueryRays< MemorySpace >                   tQueryRays{ tRays, tRayCells };
        ArborX::DistributedTree< MemorySpace >             tTree( get_comm(), tExec, tQueryBoxes );
        Kokkos::View< arborx::QueryResult *, MemorySpace > tResults( "contact results", 0 );
        Kokkos::View< int *, MemorySpace >                 tOffsets( "contact offsets", 0 );
        tTree.query( tExec, tQueryRays, arborx::IntersectionCallback< MemorySpace >{ tQueryBoxes, tQueryRays, par_rank() }, tResults, tOffsets );
        REQUIRE( tResults.extent( 0 ) == 1 );
        REQUIRE( tResults( 0 ).mOwnerRank == tExpectedRank );
        REQUIRE( tResults( 0 ).mGlobalCellIndex == 7 );
        REQUIRE( tResults( 0 ).mMeshIndex == 0 );
    }

    TEST_CASE( "Distributed contact search covers aura and remote rank scenarios", "[contact_scenarios]" )
    {
        if ( par_size() < 2 )
        {
            SUCCEED( "Requires at least two MPI ranks." );
            return;
        }

        if ( par_size() == 4 )
        {
            // Cases A and B use a 4x1 rank strip; the assumed halo width is 0.5.
            verify_distributed_contact_hit( 1, 101, 2.0f, 1.0f, 2.5f, 2.0f, 1.5f, 1.5f, 1.0f, 0.0f );
            verify_distributed_contact_hit( 1, 102, 3.5f, 1.0f, 4.0f, 2.0f, 0.5f, 1.5f, 1.0f, 0.0f );

            // Cases C and D use a 2x2 rank grid; ranks 0 and 3 are diagonal neighbors.
            verify_distributed_contact_hit( 3, 103, 4.0f, 4.0f, 4.5f, 4.5f, 3.5f, 3.5f, 1.0f, 1.0f );
            verify_distributed_contact_hit( 3, 104, 6.0f, 6.0f, 6.5f, 6.5f, 1.5f, 1.5f, 1.0f, 1.0f );
        }
        else
        {
            // Two ranks cover the adjacent-subdomain cases only.
            verify_distributed_contact_hit( 1, 101, 4.0f, 1.0f, 4.5f, 2.0f, 3.5f, 1.5f, 1.0f, 0.0f );
            verify_distributed_contact_hit( 1, 102, 6.0f, 1.0f, 6.5f, 2.0f, 1.5f, 1.5f, 1.0f, 0.0f );
        }
    }
}    // namespace moris::mtk
#endif
