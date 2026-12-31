/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_Standin_Side_Cluster.cpp
 *
 */

#include "cl_MTK_Standin_Side_Cluster.hpp"

#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Cell_Info_Factory.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"
#include "fn_trans.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace moris::mtk
{
    namespace
    {
        /// Matrix with the given number of columns from values stored row by row.
        Matrix< DDRMat > matrix_from_rows( Vector< real > const &aValues, uint aNumCols )
        {
            const uint       tNumRows = aValues.size() / aNumCols;
            Matrix< DDRMat > tMatrix( tNumRows, aNumCols );
            for ( uint iRow = 0; iRow < tNumRows; ++iRow )
            {
                for ( uint iCol = 0; iCol < aNumCols; ++iCol )
                {
                    tMatrix( iRow, iCol ) = aValues( iRow * aNumCols + iCol );
                }
            }
            return tMatrix;
        }

        //------------------------------------------------------------------------------------------------

        /// Create vertices owned by another rank. They have no index on this rank, so using one as a mesh vertex fails.
        void create_vertices(
                Vector< real > const                              &aIds,
                Vector< real > const                              &aCoords,
                uint                                               aDim,
                moris_index                                        aOwner,
                Vector< std::unique_ptr< Contact_Ghost_Vertex > > &aVertices )
        {
            const Matrix< DDRMat > tCoords = matrix_from_rows( aCoords, aDim );

            for ( uint iVertex = 0; iVertex < aIds.size(); ++iVertex )
            {
                auto tVertex     = std::make_unique< Contact_Ghost_Vertex >();
                tVertex->mId     = static_cast< moris_id >( aIds( iVertex ) );
                tVertex->mOwner  = aOwner;
                tVertex->mCoords = tCoords.get_row( iVertex );
                aVertices.emplace_back( std::move( tVertex ) );
            }
        }
    }    // namespace

    //----------------------------------------------------------------------------------------------------

    Standin_Side_Cluster::Standin_Side_Cluster(
            Standin_Bundle const &aBundle,
            moris_index           aCellIndex,
            moris_index           aIPCellIndex,
            Interpolation_Mesh   *aIPMesh )
            : mBundle( aBundle )
            , mFacetLocalCoords( matrix_from_rows( aBundle.mFacetLocalCoords, aBundle.mDim ) )
            , mFacetCoords( trans( matrix_from_rows( aBundle.mFacetCoords, aBundle.mDim ) ) )
            , mIpDisplacements( matrix_from_rows( aBundle.mIpDisplacements, aBundle.mDisplacementCols ) )
    {
        create_vertices( mBundle.mCellVertexIds, mBundle.mCellCoords, mBundle.mDim, mBundle.mOwnerRank, mCellVertices );
        create_vertices( mBundle.mIpVertexIds, mBundle.mIpVertexCoords, mBundle.mDim, mBundle.mOwnerRank, mIpVertices );

        Cell_Info_Factory tFactory;

        // integration cell; integration cells are always linear
        std::shared_ptr< Cell_Info > tPrimaryCellInfo( tFactory.create_cell_info(
                static_cast< Geometry_Type >( mBundle.mPrimaryGeometry ),
                Interpolation_Order::LINEAR ) );

        Vector< Vertex * > tCellVertices;
        for ( const std::unique_ptr< Contact_Ghost_Vertex > &tVertex : mCellVertices )
        {
            tCellVertices.push_back( tVertex.get() );
        }
        mPrimaryCell = std::make_unique< Cell_ISC >( mBundle.mPrimaryCellId, aCellIndex, mBundle.mOwnerRank, tPrimaryCellInfo, tCellVertices );
        mPrimaryCells.push_back( mPrimaryCell.get() );

        // interpolation cell
        std::shared_ptr< Cell_Info > tIpCellInfo( tFactory.create_cell_info(
                static_cast< Geometry_Type >( mBundle.mIpGeometry ),
                static_cast< Interpolation_Order >( mBundle.mIpOrder ) ) );

        Vector< Vertex * > tIpVertices;
        for ( const std::unique_ptr< Contact_Ghost_Vertex > &tVertex : mIpVertices )
        {
            if ( aIPMesh == nullptr )
            {
                tIpVertices.push_back( tVertex.get() );
                continue;
            }

            // FEM needs the imported mesh vertices, which provide the degrees of freedom
            const moris_index tIndex = aIPMesh->get_loc_entity_ind_from_entity_glb_id( tVertex->mId, EntityRank::NODE );
            tIpVertices.push_back( &aIPMesh->get_mtk_vertex( tIndex ) );
        }
        mIpCell = std::make_unique< Cell_ISC >( mBundle.mIpCellId, aIPCellIndex, mBundle.mOwnerRank, tIpCellInfo, tIpVertices );
    }

    //----------------------------------------------------------------------------------------------------

    void Standin_Side_Cluster::refresh( Standin_Bundle const &aBundle )
    {
        MORIS_ERROR( aBundle.mOwnerRank == mBundle.mOwnerRank
                             && aBundle.mMeshIndex == mBundle.mMeshIndex
                             && aBundle.mOwnerFacetIndex == mBundle.mOwnerFacetIndex
                             && aBundle.mPrimaryCellId == mBundle.mPrimaryCellId
                             && aBundle.mIpVertexIds.size() == mBundle.mIpVertexIds.size()
                             && std::equal( aBundle.mIpVertexIds.begin(), aBundle.mIpVertexIds.end(), mBundle.mIpVertexIds.begin() ),
                "Standin_Side_Cluster::refresh - the bundle describes a different facet." );

        // only the deformation changes between two remaps
        mFacetCoords     = trans( matrix_from_rows( aBundle.mFacetCoords, aBundle.mDim ) );
        mIpDisplacements = matrix_from_rows( aBundle.mIpDisplacements, aBundle.mDisplacementCols );
    }

    //----------------------------------------------------------------------------------------------------

    Vector< Cell const * > const &Standin_Side_Cluster::get_primary_cells_in_cluster( Leader_Follower ) const
    {
        return mPrimaryCells;
    }

    //----------------------------------------------------------------------------------------------------

    Cell const &Standin_Side_Cluster::get_interpolation_cell( Leader_Follower ) const
    {
        return *mIpCell;
    }

    //----------------------------------------------------------------------------------------------------

    Matrix< IndexMat > Standin_Side_Cluster::get_cell_side_ordinals( Leader_Follower ) const
    {
        return Matrix< IndexMat >( 1, 1, mBundle.mSideOrdinal );
    }

    //----------------------------------------------------------------------------------------------------

    moris_index Standin_Side_Cluster::get_cell_side_ordinal( moris_index aCellIndexInCluster, Leader_Follower ) const
    {
        MORIS_ASSERT( aCellIndexInCluster == 0, "A stand-in cluster has a single cell." );
        return mBundle.mSideOrdinal;
    }

    //----------------------------------------------------------------------------------------------------

    Vector< Vertex const * > Standin_Side_Cluster::get_vertices_in_cluster( Leader_Follower ) const
    {
        return mPrimaryCell->get_geometric_vertices_on_side_ordinal( mBundle.mSideOrdinal );
    }

    //----------------------------------------------------------------------------------------------------

    moris_index Standin_Side_Cluster::get_dim_of_param_coord( Leader_Follower ) const
    {
        return mFacetLocalCoords.n_cols();
    }

    //----------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Standin_Side_Cluster::get_vertices_local_coordinates_wrt_interp_cell( Leader_Follower ) const
    {
        return mFacetLocalCoords;
    }

    //----------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Standin_Side_Cluster::get_vertex_local_coordinate_wrt_interp_cell( Vertex const *aVertex, Leader_Follower ) const
    {
        const Vector< Vertex const * > tVertices = this->get_vertices_in_cluster();
        const auto                     tPosition = std::find( tVertices.begin(), tVertices.end(), aVertex );
        MORIS_ERROR( tPosition != tVertices.end(), "The vertex is not part of the stand-in cluster." );

        return mFacetLocalCoords.get_row( std::distance( tVertices.begin(), tPosition ) );
    }

    //----------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Standin_Side_Cluster::get_cell_local_coords_on_side_wrt_interp_cell( moris_index aCellIndexInCluster, Leader_Follower ) const
    {
        MORIS_ASSERT( aCellIndexInCluster == 0, "A stand-in cluster has a single cell." );
        return mFacetLocalCoords;
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_cell_measure( Primary_Void aPrimaryOrVoid, Leader_Follower ) const
    {
        MORIS_ERROR( aPrimaryOrVoid == Primary_Void::PRIMARY, "A stand-in cluster only provides the measure of the primary cells." );
        return mBundle.mClusterCellMeasure;
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_cell_side_measure( Primary_Void aPrimaryOrVoid, Leader_Follower ) const
    {
        MORIS_ERROR( aPrimaryOrVoid == Primary_Void::PRIMARY, "A stand-in cluster only provides the measure of the primary cells." );
        return mBundle.mClusterSideMeasure;
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_group_cell_measure( moris_index, Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "cluster group measures" );
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_group_cell_side_measure( moris_index, Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "cluster group side measures" );
    }

    //----------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Standin_Side_Cluster::compute_cluster_ig_cell_measures( Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "measures of all integration cells" );
    }

    //----------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Standin_Side_Cluster::compute_cluster_ig_cell_side_measures( Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "side measures of all integration cells" );
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_cell_measure_derivative( Matrix< DDRMat > const &, uint, Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "measure derivatives" );
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_group_cell_measure_derivative( moris_index, Matrix< DDRMat > const &, uint, Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "cluster group measure derivatives" );
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_cell_side_measure_derivative( Matrix< DDRMat > const &, uint, Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "side measure derivatives" );
    }

    //----------------------------------------------------------------------------------------------------

    real Standin_Side_Cluster::compute_cluster_group_cell_side_measure_derivative( moris_index, Matrix< DDRMat > const &, uint, Primary_Void, Leader_Follower ) const
    {
        report_unavailable( "cluster group side measure derivatives" );
    }

    //----------------------------------------------------------------------------------------------------

    void Standin_Side_Cluster::report_unavailable( std::string const &aQuantity )
    {
        const std::string tMessage = "Contact with a facet of another rank does not support " + aQuantity + ".";
        MORIS_ERROR( false, "%s", tMessage.c_str() );

        // not reached; tells the compiler that this function does not return
        throw std::logic_error( tMessage );
    }
}    // namespace moris::mtk
