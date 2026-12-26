/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_GEN_Find_Cells_Containing_Points.cpp
 *
 */

#include "fn_GEN_Find_Cells_Containing_Points.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

#if MORIS_HAVE_ARBORX
#include <ArborX.hpp>
#include <Kokkos_Core.hpp>

namespace moris::gen
{
    struct Background_Cell_Boxes
    {
        Kokkos::View< ArborX::Box*, Kokkos::HostSpace > mBoxes;
    };
}    // namespace moris::gen

namespace ArborX
{
    template<>
    struct AccessTraits< moris::gen::Background_Cell_Boxes, PrimitivesTag >
    {
        using memory_space = Kokkos::HostSpace;
        static std::size_t size( const moris::gen::Background_Cell_Boxes& aBoxes ) { return aBoxes.mBoxes.extent( 0 ); }
        static const Box&  get( const moris::gen::Background_Cell_Boxes& aBoxes, std::size_t aIndex ) { return aBoxes.mBoxes( aIndex ); }
    };

    template<>
    struct AccessTraits< moris::gen::Background_Cell_Boxes, PredicatesTag >
    {
        using memory_space = Kokkos::HostSpace;
        static std::size_t size( const moris::gen::Background_Cell_Boxes& aBoxes ) { return aBoxes.mBoxes.extent( 0 ); }
        static auto        get( const moris::gen::Background_Cell_Boxes& aBoxes, std::size_t aIndex ) { return intersects( aBoxes.mBoxes( aIndex ) ); }
    };
}    // namespace ArborX
#endif

namespace moris::gen
{
    Vector< moris_index > find_cells_containing_points(
            const Vector< Matrix< DDRMat > >& aCellBounds,
            const Matrix< DDRMat >&           aPoints )
    {
        const uint tDim = aPoints.n_rows();
        MORIS_ASSERT( tDim == 2 || tDim == 3, "Background cell search requires 2D or 3D points." );
        Vector< moris_index > tCells( aPoints.n_cols(), -1 );

#ifdef MORIS_HAVE_DEBUG
        // Loop through all cells
        for ( const auto& tBounds : aCellBounds )
        {
            MORIS_ASSERT( tBounds.n_rows() == 2 && tBounds.n_cols() == tDim, "Invalid background cell bounding box dimensions." );

            for ( uint iDim = 0; iDim < tDim; ++iDim )
            {
                // Ensure bounds are correctly ordered and finite
                MORIS_ASSERT( std::isfinite( tBounds( 0, iDim ) ) && std::isfinite( tBounds( 1, iDim ) )
                                      && tBounds( 0, iDim ) <= tBounds( 1, iDim ),
                        "Invalid background cell bounds." );
            }
        }
#endif

        // Check that points and bounds were supplied
        if ( aCellBounds.size() == 0 or aPoints.n_cols() == 0 )
        {
            return tCells;
        }

        // Lambda function to check if a point is inside a bounding box
        auto tContains = [ & ]( uint aCell, uint aPoint ) {
            for ( uint iDim = 0; iDim < tDim; ++iDim )
            {
                const real tCoordinate = aPoints( iDim, aPoint );
                if ( !std::isfinite( tCoordinate ) or tCoordinate < aCellBounds( aCell )( 0, iDim ) or tCoordinate > aCellBounds( aCell )( 1, iDim ) )
                {
                    return false;
                }
            }
            return true;
        };

#if MORIS_HAVE_ARBORX
        MORIS_ASSERT( Kokkos::is_initialized(), "Background cell search requires initialized Kokkos." );
        Kokkos::DefaultHostExecutionSpace tExecutionSpace;
        Background_Cell_Boxes             tBoxes{ Kokkos::View< ArborX::Box*, Kokkos::HostSpace >( "background_cell_boxes", aCellBounds.size() ) };
        Background_Cell_Boxes             tQueries{ Kokkos::View< ArborX::Box*, Kokkos::HostSpace >( "surface_vertex_queries", aPoints.n_cols() ) };

        // Saturation is monotone even outside float range. Outward rounding ensures
        // that converting cell bounds to float cannot discard a containing cell.
        const float tMax   = std::numeric_limits< float >::max();
        auto        tFloat = [ = ]( real aValue ) {
            return static_cast< float >( std::max( -static_cast< real >( tMax ), std::min( static_cast< real >( tMax ), aValue ) ) );
        };

        // Build ArborX box for all background cells
        for ( uint iCell = 0; iCell < aCellBounds.size(); ++iCell )
        {
            ArborX::Point tMin{ 0.0f, 0.0f, 0.0f };
            ArborX::Point tUpper{ 0.0f, 0.0f, 0.0f };
            for ( uint iDim = 0; iDim < tDim; ++iDim )
            {
                // Set the lower bound to the next representable float below the lower bound of the cell
                tMin[ iDim ] = std::nextafter( tFloat( aCellBounds( iCell )( 0, iDim ) ), -tMax );

                // Set the upper bound to the next representable float above the upper bound of the cell
                tUpper[ iDim ] = std::nextafter( tFloat( aCellBounds( iCell )( 1, iDim ) ), tMax );
            }

            // Create an ArborX box for the cell
            tBoxes.mBoxes( iCell ) = ArborX::Box{ tMin, tUpper };
        }

        // Build ArborX box for all points
        for ( uint iPoint = 0; iPoint < aPoints.n_cols(); ++iPoint )
        {
            ArborX::Point tPoint{ 0.0f, 0.0f, 0.0f };
            for ( uint iDim = 0; iDim < tDim; ++iDim )
            {
                const real tCoordinate = aPoints( iDim, iPoint );
                tPoint[ iDim ]         = std::isfinite( tCoordinate ) ? tFloat( tCoordinate ) : 0.0f;
            }
            tQueries.mBoxes( iPoint ) = ArborX::Box{ tPoint, tPoint };
        }

        // Build the BVH tree and query for candidate cells containing each point
        ArborX::BVH< Kokkos::HostSpace >        tTree( tExecutionSpace, tBoxes );
        Kokkos::View< int*, Kokkos::HostSpace > tCandidates( "background_candidates", 0 );
        Kokkos::View< int*, Kokkos::HostSpace > tOffsets( "background_offsets", 0 );
        tTree.query( tExecutionSpace, tQueries, tCandidates, tOffsets );
        tExecutionSpace.fence();

        // Loop through all points and find the first candidate cell that contains the point
        for ( uint iPoint = 0; iPoint < aPoints.n_cols(); ++iPoint )
        {
            // Loop through candidates
            for ( int iCandidate = tOffsets( iPoint ); iCandidate < tOffsets( iPoint + 1 ); ++iCandidate )
            {
                const moris_index tCell = tCandidates( iCandidate );

                // Check that the cell contains the point and that it is the first cell found (or has a lower index than the previously found cell)
                if ( ( tCells( iPoint ) < 0 or tCell < tCells( iPoint ) ) && tContains( tCell, iPoint ) )
                {
                    tCells( iPoint ) = tCell;
                }
            }
        }
#else
        // brute-force search if ArborX is not available
        for ( uint iPoint = 0; iPoint < aPoints.n_cols(); ++iPoint )
        {
            for ( uint iCell = 0; iCell < aCellBounds.size(); ++iCell )
            {
                if ( tContains( iCell, iPoint ) )
                {
                    tCells( iPoint ) = iCell;
                    break;
                }
            }
        }
#endif
        return tCells;
    }
}    // namespace moris::gen
