/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * fn_MTK_QuadraturePointMapper_Ray_ArborX_Details.cpp
 *
 */

#include "cl_MTK_Surface_Mesh.hpp"
#include "fn_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#include "cl_MTK_MappingResult.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_Tracer.hpp"
#include <ArborX_DistributedTree.hpp>
#include <unordered_map>

namespace moris::mtk::arborx
{
    template< typename MemorySpace, typename ExecutionSpace >
    QueryBoxes< MemorySpace > construct_query_boxes(
            ExecutionSpace const                                                      &aExecutionSpace,
            moris::Vector< std::pair< moris_index, moris::mtk::Surface_Mesh > > const &aTargetSurfaceMeshes )
    {
        uint const tNumCells = std::accumulate( aTargetSurfaceMeshes.begin(), aTargetSurfaceMeshes.end(), 0, []( auto a, auto b ) { return a + b.second.get_number_of_facets(); } );

        Kokkos::View< ArborX::Box *, MemorySpace > tBoxes( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:boxes" ), tNumCells );
        Kokkos::View< moris_index *, MemorySpace > tMeshIndices( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:mesh_indices" ), tNumCells );
        Kokkos::View< moris_index *, MemorySpace > tCellIndices( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:cell_indices" ), tNumCells );

        moris_index tBoxIndex = 0;
        for ( size_t iMeshIndex = 0; iMeshIndex < aTargetSurfaceMeshes.size(); ++iMeshIndex )
        {
            auto const &tSurfaceMesh = aTargetSurfaceMeshes( iMeshIndex ).second;
            for ( size_t iCellIndex = 0; iCellIndex < tSurfaceMesh.get_number_of_facets(); ++iCellIndex )
            {
                ArborX::Box                    tBox;
                moris::Matrix< moris::DDRMat > tVertices = tSurfaceMesh.get_all_vertex_coordinates_of_facet( iCellIndex );
                for ( size_t iVertexIndex = 0; iVertexIndex < tVertices.n_cols(); ++iVertexIndex )
                {
                    tBox += coordinate_to_arborx_point< ArborX::Point >( tVertices.get_column( iVertexIndex ) );
                }

                tBoxes( tBoxIndex )       = tBox;
                tMeshIndices( tBoxIndex ) = aTargetSurfaceMeshes( iMeshIndex ).first;
                tCellIndices( tBoxIndex ) = iCellIndex;
                ++tBoxIndex;
            }
        }

        return QueryBoxes< MemorySpace >{ tBoxes, tMeshIndices, tCellIndices };
    }

    template< typename MemorySpace, typename ExecutionSpace >
    QueryRays< MemorySpace > construct_query_rays(
            ExecutionSpace const            &aExecutionSpace,
            moris::mtk::MappingResult const &aMappingResult )
    {
        // use the same (curved) source points and normals as the exact ray intersection; otherwise, the search may miss candidates
        uint const tNumPoints = aMappingResult.mSourcePhysicalCoordinateNonlinear.n_cols();

        // since rays are directional, we need to double the number of rays to store rays pointing in both directions (positive and negative)
        const uint                                               tNumRays = 2 * tNumPoints;
        Kokkos::View< ArborX::Experimental::Ray *, MemorySpace > tRays( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:rays" ), tNumRays );
        Kokkos::View< moris_index *, MemorySpace >               tCellIndices( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:cell_indices" ), tNumRays );

        {    // Initialize the rays from the mapping result struct (preinitialized points and normals)
            Kokkos::parallel_for(
                    "initialize_rays",
                    Kokkos::RangePolicy< ExecutionSpace >( aExecutionSpace, 0, tNumPoints ),
                    KOKKOS_LAMBDA( size_t const iRay ) {
                        size_t const tIndex = 2 * iRay;    // store the two rays of the first point pointing in positive, then negative direction. The second ray will be at index 2*iRay and so on...

                        auto const &tCoord  = aMappingResult.mSourcePhysicalCoordinateNonlinear.get_column( iRay );
                        auto const &tNormal = aMappingResult.mNormalsNonlinear.get_column( iRay );

                        ArborX::Point const tOrigin = coordinate_to_arborx_point< ArborX::Point >( tCoord );

                        tRays( tIndex )     = ArborX::Experimental::Ray{ tOrigin, coordinate_to_arborx_point< ArborX::Experimental::Vector >( tNormal ) };
                        tRays( tIndex + 1 ) = ArborX::Experimental::Ray{ tOrigin, coordinate_to_arborx_point< ArborX::Experimental::Vector >( -1.0 * tNormal ) };

                        tCellIndices( tIndex )     = aMappingResult.mSourceCellIndex( iRay );    // ray in the positive direction
                        tCellIndices( tIndex + 1 ) = aMappingResult.mSourceCellIndex( iRay );    // ray in the negative direction
                    } );
        }

        return QueryRays< MemorySpace >{ tRays, tCellIndices };
    }

    // template< typename MemorySpace, typename ExecutionSpace >
    // QueryBoxes< MemorySpace > construct_query_boxes_from_gathered(
    //         ExecutionSpace const                       &aExecutionSpace,
    //         moris::Vector< GatheredSurfaceMesh > const &aGatheredTargetMeshes )
    // {
    //     uint const tNumCells = std::accumulate( aGatheredTargetMeshes.begin(), aGatheredTargetMeshes.end(), 0, []( auto a, const auto &b ) { return a + (uint)b.mGlobalCells.size(); } );

    //     Kokkos::View< ArborX::Box *, MemorySpace > tBoxes( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:boxes" ), tNumCells );
    //     Kokkos::View< moris_index *, MemorySpace > tMeshIndices( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:mesh_indices" ), tNumCells );
    //     Kokkos::View< moris_index *, MemorySpace > tCellIndices( Kokkos::view_alloc( aExecutionSpace, Kokkos::WithoutInitializing, "view:cell_indices" ), tNumCells );

    //     moris_index tBoxIndex = 0;
    //     for ( size_t iMeshIndex = 0; iMeshIndex < aGatheredTargetMeshes.size(); ++iMeshIndex )
    //     {
    //         auto const &tGathered = aGatheredTargetMeshes( iMeshIndex );
    //         for ( size_t iCellIndex = 0; iCellIndex < tGathered.mGlobalCells.size(); ++iCellIndex )
    //         {
    //             ArborX::Box tBox;
    //             auto const &tCellConn = tGathered.mGlobalCells( iCellIndex );
    //             for ( size_t iVertexIndex = 0; iVertexIndex < tCellConn.n_rows(); ++iVertexIndex )
    //             {
    //                 moris_index tCompactedIdx = tCellConn( iVertexIndex );
    //                 tBox += coordinate_to_arborx_point< ArborX::Point >( tGathered.mGlobalVertexCoords.get_column( tCompactedIdx ) );
    //             }

    //             tBoxes( tBoxIndex )       = tBox;
    //             tMeshIndices( tBoxIndex ) = tGathered.mMeshIndex;
    //             tCellIndices( tBoxIndex ) = (moris_index)iCellIndex;
    //             ++tBoxIndex;
    //         }
    //     }

    //     return QueryBoxes< MemorySpace >{ tBoxes, tMeshIndices, tCellIndices };
    // }

    // cell_locator_map
    // map_rays_to_boxes(
    //         moris::mtk::MappingResult const            &aMappingResult,
    //         moris::Vector< GatheredSurfaceMesh > const &aGatheredTargetMeshes )
    // {
    //     Tracer tTracer( "Quadrature Point Mapper", "Map", "Perform Raytracing with ArborX (gathered arrays)" );

    //     MORIS_ASSERT( Kokkos::is_initialized(), "Kokkos has not been initialized - needed by ArborX." );

    //     using ExecutionSpace = Kokkos::DefaultExecutionSpace;
    //     using MemorySpace    = ExecutionSpace::memory_space;
    //     ExecutionSpace tExecutionSpace{};

    //     // Construct the query boxes from all cells in the gathered target meshes
    //     QueryBoxes< MemorySpace > tQueryBoxes = construct_query_boxes_from_gathered< MemorySpace >( tExecutionSpace, aGatheredTargetMeshes );

    //     // Construct the query rays from all the points that have been initialized in the mapping result (source side points)
    //     QueryRays< MemorySpace > tQueryRays = construct_query_rays< MemorySpace >( tExecutionSpace, aMappingResult );

    //     ArborX::BVH< MemorySpace > tBoundingVolumeHierarchy( tExecutionSpace, tQueryBoxes );

    //     Kokkos::View< QueryResult *, MemorySpace > tResults( "values", 0 );
    //     Kokkos::View< int *, MemorySpace >         tOffsets( "offsets", 0 );

    //     tBoundingVolumeHierarchy.query( tExecutionSpace, tQueryRays, RayIntersectionCallback< MemorySpace >{ tQueryRays }, tResults, tOffsets );

    //     cell_locator_map tBoxRayMap;
    //     for ( size_t i = 0; i < tResults.extent( 0 ); ++i )
    //     {
    //         moris_index const tBoxIndex   = tResults( i ).mBoxIndex;
    //         moris_index const tPointIndex = tResults( i ).mPointIndex;
    //         moris_index const tMeshIndex  = tQueryBoxes.mMeshIndices( tBoxIndex );
    //         moris_index const tCellIndex  = tQueryBoxes.mCellIndices( tBoxIndex );
    //         tBoxRayMap[ tMeshIndex ][ tCellIndex ].push_back( tPointIndex );
    //     }

    //     return tBoxRayMap;
    // }


    cell_locator_map
    map_rays_to_boxes(
            moris::mtk::MappingResult const                                           &aMappingResult,
            moris::Vector< std::pair< moris_index, moris::mtk::Surface_Mesh > > const &aTargetSurfaceMeshes )
    {
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Perform Raytracing with ArborX" );

        MORIS_ASSERT( Kokkos::is_initialized(), "Kokkos has not been initialized - needed by ArborX." );

        using ExecutionSpace = Kokkos::DefaultExecutionSpace;
        using MemorySpace    = ExecutionSpace::memory_space;
        ExecutionSpace tExecutionSpace{};

        // Construct the query boxes from all cells in the target surface meshes
        QueryBoxes< MemorySpace > tQueryBoxes = construct_query_boxes< MemorySpace >( tExecutionSpace, aTargetSurfaceMeshes );

        // Construct the query rays from all the points that have been initialized in the mapping result (source side points)
        QueryRays< MemorySpace > tQueryRays = construct_query_rays< MemorySpace >( tExecutionSpace, aMappingResult );

        ArborX::BVH< MemorySpace > tBoundingVolumeHierarchy( tExecutionSpace, tQueryBoxes );
        //        ArborX::BruteForce< MemorySpace >                 tBoundingVolumeHierarchy( tExecutionSpace, tQueryBoxes ); // The brute force algorithm for comparison... much slower!

        Kokkos::View< QueryResult *, MemorySpace > tResults( "values", 0 );
        Kokkos::View< int *, MemorySpace >         tOffsets( "offsets", 0 );

        tBoundingVolumeHierarchy.query( tExecutionSpace, tQueryRays, RayIntersectionCallback< MemorySpace >{ tQueryRays }, tResults, tOffsets );

        // return the results as unordered map
        // the key determines the cell < mesh index, cluster index, cell index >
        // the value is a vector of ray indices (columns in the mapping result) that intersected with the cell
        cell_locator_map tBoxRayMap;
        for ( size_t i = 0; i < tResults.extent( 0 ); ++i )
        {
            /**
             * since ArborX treats Rays as directional objects (i.e. they can only hit on the positive side of the normal), the rays are doubled. The first ray is the original ray and the second ray is the negative ray.
             * Therefore, the indices 0 and 1 both belong to the first point, 2 and 3 to the second point and so on...
             * Since the detailed check if and where the ray actually intersects the box does not depend on the direction, we are only interested in the index of the point, not the direction (i.e. which of the two rays hit).
             *
             * The index of the ray is the index of the predicate with the direction in either positive (p) or negative (n) direction.
             *   index:    0   1   2   3   4   5   6   7   8   9
             *   rays:     0p  0n  1p  1n  2p  2n  3p  3n  4p  4n
             *   points:   0   0   1   1   2   2   3   3   4   4
             *
             *  The point index can therefore be easily calculated from the ray index by dividing by 2 and rounding down (which happens automatically in C++!).
             */

            moris_index const tBoxIndex   = tResults( i ).mBoxIndex;
            moris_index const tPointIndex = tResults( i ).mPointIndex / 2;    // index of the point from which a hitting ray originates (might be either the positive or negative ray)
            moris_index const tMeshIndex  = tQueryBoxes.mMeshIndices( tBoxIndex );
            moris_index const tCellIndex  = tQueryBoxes.mCellIndices( tBoxIndex );    // TODO @ff: This is trivial at the moment since box and cell indices are the same.
            tBoxRayMap[ tMeshIndex ][ tCellIndex ].push_back( tPointIndex );
        }

        return tBoxRayMap;
    }

    //----------------------------------------------------------------------------------------------------

    distributed_cell_locator_map
    map_rays_to_distributed_boxes(
            moris::mtk::MappingResult const                                           &aMappingResult,
            moris::Vector< std::pair< moris_index, moris::mtk::Surface_Mesh > > const &aTargetSurfaceMeshes )
    {
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Perform distributed raytracing with ArborX" );

        MORIS_ASSERT( Kokkos::is_initialized(), "Kokkos has not been initialized - needed by ArborX." );

        using ExecutionSpace = Kokkos::DefaultExecutionSpace;
        using MemorySpace    = ExecutionSpace::memory_space;
        ExecutionSpace tExecutionSpace{};

        // boxes and rays of this rank
        QueryBoxes< MemorySpace > tQueryBoxes = construct_query_boxes< MemorySpace >( tExecutionSpace, aTargetSurfaceMeshes );
        QueryRays< MemorySpace >  tQueryRays  = construct_query_rays< MemorySpace >( tExecutionSpace, aMappingResult );

        // search the boxes of all ranks
        ArborX::DistributedTree< MemorySpace > tTree( get_comm(), tExecutionSpace, tQueryBoxes );

        Kokkos::View< DistributedQueryResult *, MemorySpace > tResults( "values", 0 );
        Kokkos::View< int *, MemorySpace >                    tOffsets( "offsets", 0 );
        tTree.query(
                tExecutionSpace,
                tQueryRays,
                DistributedRayIntersectionCallback< MemorySpace >{ tQueryBoxes, static_cast< moris_index >( par_rank() ) },
                tResults,
                tOffsets );

        // group the rays by cell; two consecutive rays belong to one point, see map_rays_to_boxes()
        distributed_cell_locator_map tBoxRayMap;
        for ( size_t iResult = 0; iResult < tResults.extent( 0 ); ++iResult )
        {
            DistributedQueryResult const &tResult = tResults( iResult );
            tBoxRayMap[ tResult.mOwnerRank ][ tResult.mMeshIndex ][ tResult.mCellIndex ].push_back( tResult.mRayIndex / 2 );
        }

        return tBoxRayMap;
    }
}    // namespace moris::mtk::arborx
