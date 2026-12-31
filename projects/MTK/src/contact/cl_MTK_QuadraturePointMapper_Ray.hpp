/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_QuadraturePointMapper_Ray.hpp
 *
 */
#pragma once

#include "cl_MTK_QuadraturePointMapper.hpp"
#include "cl_MTK_Side_Set.hpp"
#include "cl_MTK_Integration_Surface_Mesh.hpp"
#include "cl_MTK_Integration_Mesh.hpp"
#include "cl_MTK_Standin_Side_Cluster.hpp"

#include <map>
#include <memory>
#include <tuple>

namespace moris::mtk
{
    class QuadraturePointMapper_Ray : public QuadraturePointMapper
    {

      public:
        ~QuadraturePointMapper_Ray() override = default;

        QuadraturePointMapper_Ray(
                mtk::Integration_Mesh                                 *aIGMesh,
                Vector< Side_Set const * >                            &aSideSets,
                const Vector< std::pair< moris_index, moris_index > > &aCandidatePairs );

        // void update_displacements( std::vector<std::tuple<moris_index, moris_index, Matrix<DDRMat>>> const &aFacetVertexDisplacements );
        void update_ip_element_displacements( std::vector< std::tuple< moris_index, Matrix< DDRMat > > > const &aIPElementDisplacements );

        /**
         * @brief Set the mesh that provides the vertices of facets that belong to other ranks.
         * Without it, such facets can be mapped but not used for assembly.
         */
        void set_interpolation_mesh( Interpolation_Mesh *aIPMesh ) { mIPMesh = aIPMesh; }

        /**
         * @brief Cluster for a cluster index of a mapping result.
         * Indices beyond the clusters of the side set refer to facets of other ranks.
         */
        Cluster const *get_cluster( moris_index aMeshIndex, moris_index aClusterIndex ) const;

        /** @brief Whether a cluster index of a mapping result refers to a facet of another rank. */
        bool is_remote_cluster( moris_index aMeshIndex, moris_index aClusterIndex ) const;

      protected:
        Vector< Integration_Surface_Mesh > const &get_surface_meshes() const
        {
            return mSurfaceMeshes;
        }

        const Vector< Integration_Surface_Mesh > &get_reference_surface_meshes() const
        {
            return mReferenceSurfaceMeshes;
        }

        /// A facet of another rank with the indices used for it in mapping results.
        struct Remote_Facet
        {
            Standin_Side_Cluster const *mCluster      = nullptr;
            moris_index                 mCellIndex    = gNoIndex;
            moris_index                 mClusterIndex = gNoIndex;
        };

        /// Owner rank, mesh index, and facet index in the owner's surface mesh.
        using Facet_Key = std::tuple< moris_index, moris_index, moris_index >;

        /**
         * @brief Get the current state of facets that belong to other ranks.
         * Collective: every rank has to call this function, possibly without facets.
         */
        std::map< Facet_Key, Remote_Facet > acquire_remote_facets( Vector< Facet_Key > const &aFacets ) const;

        MappingResult initialize_source_points( moris_index aSourceMeshIndex, Matrix< DDRMat > const &aParametricCoordinates ) const;

      private:
        static auto initialize_surface_meshes(
                Integration_Mesh const                *aIGMesh,
                Vector< mtk::Side_Set const * > const &aSideSets ) -> Vector< Integration_Surface_Mesh >;

        void write_surface_mesh_json() const;

        // data
        Vector< Integration_Surface_Mesh > mSurfaceMeshes;             // stores the surface meshes in their current (possibly deformed) state
        Vector< Integration_Surface_Mesh > mReferenceSurfaceMeshes;    // stores the surface meshes in their original state (not deformed)

        Integration_Mesh const *mIGMesh = nullptr;
        Interpolation_Mesh     *mIPMesh = nullptr;

        // Facets of other ranks that were needed so far. They are kept for all remaps, because contact clusters
        // refer to them, and their position in the list determines their indices.
        mutable Vector< std::unique_ptr< Standin_Side_Cluster > > mRemoteClusters;
        mutable std::map< Facet_Key, moris_index >                mRemoteClusterPositions;
    };
}    // namespace moris::mtk
