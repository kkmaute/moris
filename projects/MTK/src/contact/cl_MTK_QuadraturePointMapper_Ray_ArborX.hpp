/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_QuadraturePointMapper_Ray_ArborX.hpp
 *
 */
#pragma once
#include "cl_Map.hpp"
#include <memory>
#include <utility>
#include <tuple>
#include "cl_MTK_Standin_Side_Cluster.hpp"
#include "cl_MTK_Integration_Mesh.hpp"

#include "cl_MTK_QuadraturePointMapper_Ray.hpp"
#include "cl_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"

namespace moris::mtk
{
    class Standin_Side_Cluster;

    class QuadraturePointMapper_ArborX : public QuadraturePointMapper_Ray
    {
      public:
        QuadraturePointMapper_ArborX(
                mtk::Integration_Mesh                                 *aIGMesh,
                Vector< Side_Set const * >                            &aSideSets,
                const Vector< std::pair< moris_index, moris_index > > &aCandidatePairs )
                : QuadraturePointMapper_Ray( aIGMesh, aSideSets, aCandidatePairs )
        { mNumLocalIGCells = aIGMesh->get_num_elems(); }

        MappingResult map( moris_index aSourceMeshIndex, Matrix< DDRMat > const &aParametricCoordinates, real aMaxNegativeRayLength, real aMaxPositiveRayLength ) const override;

        void                      initialize_parallel_contact( Interpolation_Mesh *aIPMesh, real aMaxNegativeRayLength, real aMaxPositiveRayLength );
        Cluster const            *get_cluster( moris_index aMeshIndex, moris_index aClusterIndex ) const;
        Vector< Cluster const * > get_remote_clusters( moris_index aMeshIndex ) const;

      private:
        Vector< std::pair< moris_index, Surface_Mesh > > get_target_surface_meshes( moris_index aSourceMeshIndex ) const;
        void                                             check_cell_intersections( MappingResult &aMappingResult, real aMaxNegativeRayLength, real aMaxPositiveRayLength, arborx::distributed_cell_locator_map const &aBoxRayMap ) const;

        // narrow supply: fetch data bundles for foreign candidate cells, build stand-in clusters
        void acquire_stand_in_clusters( arborx::distributed_cell_locator_map const &aBoxRayMap ) const;

        // Stand-ins are keyed by owner rank, side-set index and owner-local IG cell index.
        mutable moris::map< std::tuple< moris_index, moris_index, moris_index >, std::shared_ptr< Standin_Side_Cluster > > mStandInRegistry;
        mutable moris::map< std::tuple< moris_index, moris_index, moris_index >, moris_index >                             mStandInClusterIndices;
        mutable moris::map< moris_index, Vector< Cluster const * > >                                                       mRemoteClusters;
        Interpolation_Mesh                                                                                                *mIPMesh          = nullptr;
        moris_index                                                                                                        mNumLocalIGCells = 0;
    };
}    // namespace moris::mtk
