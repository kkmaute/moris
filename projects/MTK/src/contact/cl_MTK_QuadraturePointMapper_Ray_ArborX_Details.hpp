/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp
 *
 */
#pragma once
#include "moris_typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_MTK_MappingResult.hpp"
#include "cl_MTK_Surface_Mesh.hpp"

#include <ArborX.hpp>
#include <ArborX_Box.hpp>
#include <Kokkos_Macros.hpp>
#include <Kokkos_View.hpp>
#include <decl/Kokkos_Declare_SERIAL.hpp>
#include <sys/types.h>
#include <unordered_map>
#include <utility>

using moris::moris_index;

namespace moris::mtk::arborx
{
    template< typename T >
    using index_map = std::unordered_map< moris_index, T >;

    /**
     * @brief Datastructure to organize and store the mapping of multiple rays onto cells (boxes) in multiple meshes.
     * The first index is the mesh index, the second index is the cell index in that mesh (assuming that it has a continuous numbering as in the mtk::SurfaceMesh).
     * The values are the indices of the rays that intersect with the respective cell.
     */
    using cell_locator_map = index_map< index_map< moris::Vector< moris_index > > >;

    /**
     * @brief Owner-aware variant of cell_locator_map for the distributed raytracing stage.
     * Level 1: rank owning the hit cell; level 2: mesh index (rank-consistent through Set communicator);
     * level 3: local cell index for own-rank results, global cell id for foreign results.
     * The values are the indices of the rays that intersect with the respective cell.
     */
    using distributed_cell_locator_map = index_map< index_map< index_map< moris::Vector< moris_index > > > >;

    /**
     * @brief Lightweight container holding the arrays produced by gather_surface_mesh_arrays
     * for one surface mesh. Used to perform global raytracing against assembled arrays.
     */
    struct GatheredSurfaceMesh
    {
        moris_index                             mMeshIndex = -1;
        moris::Vector< moris::Matrix< moris::IndexMat > > mGlobalCells;    // cell -> compacted vertex indices
        moris::Matrix< moris::IndexMat >        mGlobalCellIds;          // original global cell ids
        moris::Matrix< moris::IndexMat >        mGlobalCellOwners;       // owning proc for each cell
        moris::Matrix< moris::IndexMat >        mGlobalVertexIds;       // original global vertex ids for compacted coords
        moris::Matrix< moris::DDRMat >          mGlobalVertexCoords;    // (d x n) coords
    };

    /**
     * @brief Converts a moris::Matrix< moris::DDRMat > to an ArborX::Point or ArborX::Vector.
     * @tparam T The type of the ArborX object to be returned (Point or Vector)
     * @param aMatrix The matrix to be converted (either 3x1 or 2x1)
     * @return The converted ArborX object
     */
    template< typename T >
    T coordinate_to_arborx_point( moris::Matrix< moris::DDRMat > const &aMatrix );

    template< typename MemorySpace >
    struct QueryBoxes
    {
        explicit QueryBoxes(
                Kokkos::View< ArborX::Box *, MemorySpace > aBoxes,
                Kokkos::View< moris_index *, MemorySpace > aMeshIndices,
                Kokkos::View< moris_index *, MemorySpace > aCellIndices,
                Kokkos::View< moris_index *, MemorySpace > aGlobalCellIds )
                : mBoxes( std::move( aBoxes ) )
                , mMeshIndices( std::move( aMeshIndices ) )
                , mCellIndices( std::move( aCellIndices ) )
                , mGlobalCellIds( std::move( aGlobalCellIds ) )
        {
        }
        [[nodiscard]] KOKKOS_FUNCTION
                std::size_t
                size() const
        {
            return mBoxes.extent( 0 );
        }
        KOKKOS_FUNCTION
        ArborX::Box const &operator()( std::size_t i ) const
        {
            return mBoxes( i );
        }

        Kokkos::View< ArborX::Box *, MemorySpace > mBoxes;
        Kokkos::View< moris_index *, MemorySpace > mMeshIndices;
        Kokkos::View< moris_index *, MemorySpace > mCellIndices;
        Kokkos::View< moris_index *, MemorySpace > mGlobalCellIds;
    };

    template< typename MemorySpace >
    struct QueryRays
    {
        explicit QueryRays( Kokkos::View< ArborX::Experimental::Ray *, MemorySpace > aRays,
                Kokkos::View< moris_index *, MemorySpace >                           aCellIndices )
                : mRays( std::move( aRays ) )
                , mCellIndices( std::move( aCellIndices ) )
        {
        }

        [[nodiscard]] KOKKOS_FUNCTION
                std::size_t
                size() const
        {
            return mRays.extent( 0 );
        }

        KOKKOS_FUNCTION
        ArborX::Experimental::Ray const &operator()( std::size_t i ) const
        {
            return mRays( i );
        }
        Kokkos::View< ArborX::Experimental::Ray *, MemorySpace > mRays;
        Kokkos::View< moris_index *, MemorySpace >               mCellIndices;
    };

    struct QueryResult
    {
        moris_index mPointIndex;
        moris_index mBoxIndex;
        moris_index mMeshIndex;
        moris_index mGlobalCellIndex;
        moris_index mOwnerRank;
    };

    template< typename MemorySpace >
    struct IntersectionCallback
    {
        template< typename Predicate, typename OutputFunctor >
        KOKKOS_FUNCTION void operator()( Predicate const &predicate, int const primitive_index, OutputFunctor const &out ) const
        {
            int const predicate_index = ArborX::getData( predicate );
            //            uint const tBocCellIndex   = mQueryBoxes.mCellIndices( primitive_index );
            //            uint const tBoxMeshIndex   = mQueryBoxes.mMeshIndices( primitive_index );
            //            uint const tRayCellIndex   = mQueryRays.mCellIndices( predicate_index );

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
            moris_index const tPointIndex = predicate_index / 2;
            out( QueryResult{
                    tPointIndex,
                    primitive_index,
                    mQueryBoxes.mMeshIndices( primitive_index ),
                    mQueryBoxes.mGlobalCellIds( primitive_index ),
                    static_cast< moris_index >( mOwnerRank ) } );
        }
        QueryBoxes< MemorySpace > mQueryBoxes;
        QueryRays< MemorySpace >  mQueryRays;
        int                       mOwnerRank;
    };

    template< typename MemorySpace, typename ExecutionSpace >
    QueryBoxes< MemorySpace > construct_query_boxes( ExecutionSpace const &aExecutionSpace, moris::Vector< std::pair< moris_index, moris::mtk::Surface_Mesh > > const &aTargetSurfaceMeshes );

    template< typename MemorySpace, typename ExecutionSpace >
    QueryRays< MemorySpace > construct_query_rays( ExecutionSpace const &iRay, moris::mtk::MappingResult const &aMappingResult );

    //    /**
    //     * @brief To be able to use the tuple as a key in the unordered_map, we need to define a hash function for it.
    //     * The logic is based on https://stackoverflow.com/questions/20834838/using-tuple-in-unordered-map and the cantor pairing function
    //     * from https://stackoverflow.com/questions/38965931/hash-function-for-3-integers.
    //     */
    //    struct cell_locator_hash : public std::unary_function< cell_locator_tuple, std::size_t >
    //    {
    //        static std::size_t cantor_pairing( std::size_t a, std::size_t b )
    //        {
    //            return ( a + b ) * ( a + b + 1 ) / 2 + b;
    //        }
    //        std::size_t operator()( const cell_locator_tuple &k ) const
    //        {
    //            return cantor_pairing( std::get< 0 >( k ), cantor_pairing( std::get< 1 >( k ), std::get< 2 >( k ) ) );
    //        }
    //    };

    //    std::unordered_map< cell_locator_tuple, moris::Vector< moris_index >, cell_locator_hash >
    distributed_cell_locator_map
    map_rays_to_boxes(
            moris::mtk::MappingResult const                                           &aMappingResult,
            moris::Vector< std::pair< moris_index, moris::mtk::Surface_Mesh > > const &aTargetSurfaceMeshes );

    // Overload that accepts pre-gathered global arrays for target meshes.
    cell_locator_map
    map_rays_to_boxes(
            moris::mtk::MappingResult const            &aMappingResult,
            moris::Vector< GatheredSurfaceMesh > const &aGatheredTargetMeshes );

}    // namespace moris::mtk::arborx

namespace ArborX
{
    using moris::mtk::arborx::QueryBoxes;
    using moris::mtk::arborx::QueryRays;

    template< typename MemorySpace >
    struct AccessTraits< QueryRays< MemorySpace >, PredicatesTag >
    {
        using memory_space = MemorySpace;

        // Function to return the number of queries
        static KOKKOS_FUNCTION std::size_t size( QueryRays< MemorySpace > const &rays )
        {
            return rays.size();
        }

        // Function to construct a predicate from a query at a given index
        static KOKKOS_FUNCTION auto get( QueryRays< MemorySpace > const &rays, std::size_t i )
        {
            return attach( intersects( rays( i ) ), i );    // returns this predicate value and attaches the predicates index as extra data to it.
        }
    };

    template< typename MemorySpace >
    struct AccessTraits< QueryBoxes< MemorySpace >, PrimitivesTag >
    {
        using memory_space = MemorySpace;

        // Function to return the number of primitives
        static KOKKOS_FUNCTION std::size_t size( QueryBoxes< MemorySpace > const &primitives )
        {
            return primitives.size();
        }

        // Function to return a primitive at a given index
        static KOKKOS_FUNCTION auto get( QueryBoxes< MemorySpace > const &primitives, std::size_t i )
        {
            return primitives( i );    // Assuming primitives(i) returns a Box
        }
    };
}    // namespace ArborX
