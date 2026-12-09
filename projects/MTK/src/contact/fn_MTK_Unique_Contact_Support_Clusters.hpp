/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 */

#ifndef MORIS_MTK_UNIQUE_CONTACT_SUPPORT_CLUSTERS_HPP_
#define MORIS_MTK_UNIQUE_CONTACT_SUPPORT_CLUSTERS_HPP_

#include <algorithm>
#include <set>
#include <tuple>
#include <utility>

#include "cl_MTK_Cluster.hpp"
#include "cl_MTK_Cell.hpp"
#include "cl_MTK_Vertex.hpp"
#include "cl_Vector.hpp"

namespace moris::mtk
{
    // Select dependency-only representatives within ONE source side set.
    // Different IG facets of the same IP cell need only one registration object.
    // Do not use this for active contact clusters: their quadrature contributions
    // remain distinct even when their interpolation cells are identical.
    inline Vector< Cluster const * >
    get_unique_contact_support_clusters( Vector< Cluster const * > const &aClusters )
    {
        struct Support_Key
        {
            moris_id            mOwner;
            moris_id            mCellId;
            Geometry_Type       mGeometryType;
            Interpolation_Order mInterpolationOrder;
            Vector< moris_id >  mVertexIds;
        };
        struct Support_Key_Less
        {
            bool operator()( Support_Key const &aLeft, Support_Key const &aRight ) const
            {
                auto const tLeftPrefix  = std::tie( aLeft.mOwner, aLeft.mCellId, aLeft.mGeometryType, aLeft.mInterpolationOrder );
                auto const tRightPrefix = std::tie( aRight.mOwner, aRight.mCellId, aRight.mGeometryType, aRight.mInterpolationOrder );
                if ( tLeftPrefix != tRightPrefix )
                {
                    return tLeftPrefix < tRightPrefix;
                }
                return std::lexicographical_compare(
                        aLeft.mVertexIds.begin(),
                        aLeft.mVertexIds.end(),
                        aRight.mVertexIds.begin(),
                        aRight.mVertexIds.end() );
            }
        };
        std::set< Support_Key, Support_Key_Less > tSeen;
        Vector< Cluster const * >                 tUniqueClusters;
        tUniqueClusters.reserve( aClusters.size() );

        for ( Cluster const *tCluster : aClusters )
        {
            Cell const        &tIPCell = tCluster->get_interpolation_cell();
            Vector< moris_id > tVertexIds;
            tVertexIds.reserve( tIPCell.get_number_of_vertices() );
            for ( Vertex const *tVertex : tIPCell.get_vertex_pointers() )
            {
                tVertexIds.push_back( tVertex->get_id() );
            }

            // Stand-ins for different IG cells have different local proxy indices.
            // Use the physical IP identity and ordered connectivity instead.
            Support_Key tKey = {
                tIPCell.get_owner(),
                tIPCell.get_id(),
                tIPCell.get_geometry_type(),
                tIPCell.get_interpolation_order(),
                std::move( tVertexIds )
            };
            if ( tSeen.insert( std::move( tKey ) ).second )
            {
                tUniqueClusters.push_back( tCluster );
            }
        }
        return tUniqueClusters;
    }
}    // namespace moris::mtk

#endif
