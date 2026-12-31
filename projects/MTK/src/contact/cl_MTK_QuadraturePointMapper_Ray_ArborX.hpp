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
#include "cl_MTK_QuadraturePointMapper_Ray.hpp"
#include "fn_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"

namespace moris::mtk
{
    class QuadraturePointMapper_ArborX : public QuadraturePointMapper_Ray
    {
      public:
        QuadraturePointMapper_ArborX(
                mtk::Integration_Mesh                                 *aIGMesh,
                Vector< Side_Set const * >                            &aSideSets,
                const Vector< std::pair< moris_index, moris_index > > &aCandidatePairs )
                : QuadraturePointMapper_Ray( aIGMesh, aSideSets, aCandidatePairs ) {};

        MappingResult map( moris_index aSourceMeshIndex, Matrix< DDRMat > const &aParametricCoordinates, real aMaxNegativeRayLength, real aMaxPositiveRayLength ) const override;

        // void update_facet_displacements( std::vector<std::tuple<moris_index, moris_index, Matrix<DDRMat>>> const &aFacetVertexDisplacements ) override;

      private:
        Vector< std::pair< moris_index, Surface_Mesh > > get_target_surface_meshes( moris_index aSourceMeshIndex ) const;
        // void                                                         check_cell_intersections( MappingResult &tMappingResult, real aMaxNegativeRayLength, real aMaxPositiveRayLength, arborx::cell_locator_map const &tBoxRayMap, const std::unordered_map< moris_index, moris::mtk::arborx::GatheredSurfaceMesh > *aGatheredMeshes = nullptr ) const;
        void check_cell_intersections( MappingResult &tMappingResult, real aMaxNegativeRayLength, real aMaxPositiveRayLength, arborx::distributed_cell_locator_map const &aBoxRayMap ) const;

        /// Facet that might be hit, either of this rank or of another one, with the indices used in the mapping result.
        struct Target_Facet
        {
            Cluster const          *mCluster         = nullptr;
            uint                    mLocalIndex      = 0;          // position of the cell in the cluster
            Matrix< DDRMat > const *mIPDisplacements = nullptr;    // null before the first displacement update
            Matrix< DDRMat >        mCoordinates;                  // deformed coordinates, one column per vertex
            moris_index             mCellIndex    = gNoIndex;
            moris_index             mClusterIndex = gNoIndex;
        };

        void intersect_target_facet( MappingResult &aMappingResult, real aMaxNegativeRayLength, real aMaxPositiveRayLength, moris_index aTargetMeshIndex, Target_Facet const &aTarget, Vector< moris_index > const &aRayIndices ) const;

        // mutable bool                                                                     mGatheredTargetMeshesDirty = true;
        // mutable std::unordered_map< moris_index, Vector< arborx::GatheredSurfaceMesh > > mCachedGatheredTargetMeshes;
    };
}    // namespace moris::mtk
