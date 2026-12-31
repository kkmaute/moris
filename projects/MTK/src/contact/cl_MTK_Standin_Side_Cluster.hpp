/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_Standin_Side_Cluster.hpp
 *
 */

#ifndef PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SIDE_CLUSTER_HPP_
#define PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SIDE_CLUSTER_HPP_

#include "cl_MTK_Cell_ISC.hpp"
#include "cl_MTK_Cluster.hpp"
#include "cl_MTK_Contact_Ghost_Vertex.hpp"
#include "cl_MTK_Standin_Supply.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"

#include <memory>

namespace moris::mtk
{
    class Interpolation_Mesh;

    /**
     * @brief Side cluster on this rank for a single surface facet that belongs to another rank.
     *
     * It provides the geometry and the interpolation data needed to map onto the facet and to assemble
     * contact terms with it as follower. The measures are those of the owner's complete cluster. Their
     * derivatives are not available, so shape sensitivities cannot use a stand-in.
     */
    class Standin_Side_Cluster : public Cluster
    {
      public:
        /**
         * @param aBundle Facet data received from the owner.
         * @param aCellIndex Index for the integration cell; must not be used by a cell of this rank.
         * @param aIPCellIndex Index for the interpolation cell; must not be used by a cell of this rank.
         * @param aIPMesh Mesh with the imported vertices of the interpolation cell. Without a mesh, the
         *                cluster creates its own vertices and can only be used for mapping.
         */
        Standin_Side_Cluster(
                Standin_Bundle const &aBundle,
                moris_index           aCellIndex,
                moris_index           aIPCellIndex,
                Interpolation_Mesh   *aIPMesh = nullptr );

        // the cells refer to vertices stored in this object
        Standin_Side_Cluster( Standin_Side_Cluster const & )            = delete;
        Standin_Side_Cluster &operator=( Standin_Side_Cluster const & ) = delete;

        /** @brief Update the deformation; the bundle has to describe the same facet. */
        void refresh( Standin_Bundle const &aBundle );

        /** @brief Nodal displacements of the interpolation cell; one row per node. */
        Matrix< DDRMat > const &get_ip_displacements() const { return mIpDisplacements; }

        /** @brief Deformed facet coordinates; one column per vertex. */
        Matrix< DDRMat > const &get_facet_coordinates() const { return mFacetCoords; }

        // ----- Cluster interface -----

        bool is_trivial( Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override { return false; }

        uint get_num_primary_cells() const override { return 1; }

        Vector< Cell const * > const &get_primary_cells_in_cluster( Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Cell const &get_interpolation_cell( Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Matrix< IndexMat > get_cell_side_ordinals( Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        moris_index get_cell_side_ordinal( moris_index aCellIndexInCluster, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Vector< Vertex const * > get_vertices_in_cluster( Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        moris_index get_dim_of_param_coord( Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Matrix< DDRMat > get_vertices_local_coordinates_wrt_interp_cell( Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Matrix< DDRMat > get_vertex_local_coordinate_wrt_interp_cell( Vertex const *aVertex, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Matrix< DDRMat > get_cell_local_coords_on_side_wrt_interp_cell( moris_index aCellIndexInCluster, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        real compute_cluster_cell_measure( Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        real compute_cluster_cell_side_measure( Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        // ----- not available for facets of other ranks -----

        real compute_cluster_group_cell_measure( moris_index aDiscretizationMeshIndex, Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        real compute_cluster_group_cell_side_measure( moris_index aDiscretizationMeshIndex, Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Matrix< DDRMat > compute_cluster_ig_cell_measures( Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        Matrix< DDRMat > compute_cluster_ig_cell_side_measures( Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        real compute_cluster_cell_measure_derivative( Matrix< DDRMat > const &aPerturbedVertexCoords, uint aDirection, Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        real compute_cluster_group_cell_measure_derivative( moris_index aDiscretizationMeshIndex, Matrix< DDRMat > const &aPerturbedVertexCoords, uint aDirection, Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        real compute_cluster_cell_side_measure_derivative( Matrix< DDRMat > const &aPerturbedVertexCoords, uint aDirection, Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

        real compute_cluster_group_cell_side_measure_derivative( moris_index aDiscretizationMeshIndex, Matrix< DDRMat > const &aPerturbedVertexCoords, uint aDirection, Primary_Void aPrimaryOrVoid = Primary_Void::PRIMARY, Leader_Follower aIsLeader = Leader_Follower::LEADER ) const override;

      private:
        /// Report a quantity that only the owner of the facet could compute.
        [[noreturn]] static void report_unavailable( std::string const &aQuantity );

        // identity of the facet and measures of the owner's cluster
        Standin_Bundle mBundle;

        // geometry of the facet; the coordinates and the displacements change with every remap
        Matrix< DDRMat > mFacetLocalCoords;    // one row per vertex
        Matrix< DDRMat > mFacetCoords;         // one column per vertex
        Matrix< DDRMat > mIpDisplacements;     // one row per node

        // cells with their vertices
        Vector< std::unique_ptr< Contact_Ghost_Vertex > > mCellVertices;
        Vector< std::unique_ptr< Contact_Ghost_Vertex > > mIpVertices;
        std::unique_ptr< Cell_ISC >                       mPrimaryCell;
        std::unique_ptr< Cell_ISC >                       mIpCell;
        Vector< Cell const * >                            mPrimaryCells;
    };
}    // namespace moris::mtk

#endif
