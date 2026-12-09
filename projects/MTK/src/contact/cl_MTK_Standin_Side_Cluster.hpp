/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 */

#ifndef PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SIDE_CLUSTER_HPP_
#define PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SIDE_CLUSTER_HPP_

#include <memory>

#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"
#include "moris_typedefs.hpp"
#include "cl_MTK_Cluster.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Cell_Proxy.hpp"
#include "cl_MTK_Vertex_Proxy.hpp"
#include "cl_MTK_Standin_Supply.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"

namespace moris::mtk
{
    /**
     * Contact cluster for a cell supplied by another rank.
     * Stores its geometry and interpolation data for local mapping and assembly.
     */
    class Standin_Side_Cluster : public mtk::Cluster
    {
      public:
        explicit Standin_Side_Cluster( Standin_Bundle aBundle, Interpolation_Mesh *aIPMesh = nullptr );

        void set_local_indices( moris_index aCellIndex, moris_index aIPIndex )
        {
            mPrimaryProxy.mIndex = aCellIndex;
            mIpProxy.mIndex      = aIPIndex;
        }

        // replace the bundle contents for the SAME cell (current deformed state); called on remap
        void
        refresh( Standin_Bundle aBundle );

        Standin_Bundle const &
        get_bundle() const
        {
            return mBundle;
        }

        // Interpolation-cell displacement coefficients supplied by the owning rank.
        Matrix< DDRMat > const &
        get_ip_displacements() const
        {
            return mIpDisplacements;
        }

        // Deformed facet coordinates, with spatial components stored in rows.
        Matrix< DDRMat > const &
        get_cell_coords() const
        {
            return mCellCoords;
        }

        // ----- mtk::Cluster -----
        bool
        is_trivial( const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override
        {
            return false;
        }

        Vector< moris::mtk::Cell const * > const &
        get_primary_cells_in_cluster( const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        moris::mtk::Cell const &
        get_interpolation_cell( const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        Vector< moris::mtk::Vertex const * >
        get_vertices_in_cluster( const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        Matrix< DDRMat >
        get_vertices_local_coordinates_wrt_interp_cell( const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        Matrix< DDRMat >
        get_vertex_local_coordinate_wrt_interp_cell(
                moris::mtk::Vertex const  *aVertex,
                const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        moris_index
        get_dim_of_param_coord( const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        uint
        get_num_primary_cells() const override;

        Matrix< IndexMat >
        get_cell_side_ordinals( const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        moris_index
        get_cell_side_ordinal(
                moris::moris_index         aCellIndexInCluster,
                const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        Matrix< DDRMat >
        get_cell_local_coords_on_side_wrt_interp_cell(
                moris::moris_index         aLeaderClusterLocalIndex,
                const mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_cell_measure(
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_group_cell_measure(
                const moris_index          aDiscretizationMeshIndex,
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        Matrix< DDRMat >
        compute_cluster_ig_cell_measures(
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_cell_measure_derivative(
                const Matrix< DDRMat >    &aPerturbedVertexCoords,
                uint                       aDirection,
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_group_cell_measure_derivative(
                const moris_index          aDiscretizationMeshIndex,
                const Matrix< DDRMat >    &aPerturbedVertexCoords,
                uint                       aDirection,
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_cell_side_measure(
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_group_cell_side_measure(
                const moris_index          aDiscretizationMeshIndex,
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        Matrix< DDRMat >
        compute_cluster_ig_cell_side_measures(
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_cell_side_measure_derivative(
                const Matrix< DDRMat >    &aPerturbedVertexCoords,
                uint                       aDirection,
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

        real
        compute_cluster_group_cell_side_measure_derivative(
                const moris_index          aDiscretizationMeshIndex,
                const Matrix< DDRMat >    &aPerturbedVertexCoords,
                uint                       aDirection,
                const mtk::Primary_Void    aPrimaryOrVoid = mtk::Primary_Void::PRIMARY,
                const mtk::Leader_Follower aIsLeader      = mtk::Leader_Follower::LEADER ) const override;

      private:
        Standin_Bundle mBundle;

        // owned proxy geometry
        Vector< Vertex_Proxy >            mCellVertexStorage;
        Vector< Vertex_Proxy >            mIpVertexStorage;
        Vector< Vertex * >                mCellVertexPtrs;
        Vector< Vertex * >                mIpVertexPtrs;
        Cell_Proxy                        mPrimaryProxy;
        Cell_Proxy                        mIpProxy;
        std::shared_ptr< mtk::Cell_Info > mIpCellInfoOwner;
        std::shared_ptr< mtk::Cell_Info > mPrimaryCellInfoOwner;
        Vector< Cell const * >            mPrimaryCells;

        Matrix< DDRMat > mPrimaryCoords;
        Matrix< DDRMat > mCellCoords;          // dim x nv
        Matrix< DDRMat > mFacetLocalCoords;    // nv x dim
        Matrix< DDRMat > mIpDisplacements;     // dispRows x dispCols
    };
}    // namespace moris::mtk

#endif
