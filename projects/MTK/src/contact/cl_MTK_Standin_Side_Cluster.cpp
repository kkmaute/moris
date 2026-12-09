/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 */

#include "cl_MTK_Standin_Side_Cluster.hpp"

#include "cl_MTK_Cell_Info_Factory.hpp"
#include <algorithm>

namespace moris::mtk
{

    Standin_Side_Cluster::Standin_Side_Cluster( Standin_Bundle aBundle, Interpolation_Mesh *aIPMesh )
            : mBundle( std::move( aBundle ) )
    {
        uint const tDim = mBundle.mDim;
        uint const tNv  = mBundle.mNumCellVerts;
        uint const tNip = mBundle.mNumIpVerts;

        // unpack stored matrices
        mPrimaryCoords.set_size( tDim, tNv );
        for ( uint tIv = 0; tIv < tNv; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mPrimaryCoords( tId, tIv ) = mBundle.mCellCoords( tIv * tDim + tId );
            }
        }

        mCellCoords.set_size( tDim, mBundle.mNumFacetVerts );
        for ( uint tIv = 0; tIv < mBundle.mNumFacetVerts; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mCellCoords( tId, tIv ) = mBundle.mFacetCoords( tIv * tDim + tId );
            }
        }

        mFacetLocalCoords.set_size( mBundle.mNumFacetVerts, tDim );
        for ( uint tIv = 0; tIv < mBundle.mNumFacetVerts; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mFacetLocalCoords( tIv, tId ) = mBundle.mFacetLocalCoords( tIv * tDim + tId );
            }
        }

        mIpDisplacements.set_size( mBundle.mDispRows, mBundle.mDispCols );
        for ( uint tR = 0; tR < mBundle.mDispRows; ++tR )
        {
            for ( uint tC = 0; tC < mBundle.mDispCols; ++tC )
            {
                mIpDisplacements( tR, tC ) = mBundle.mIpDisplacements( tR * mBundle.mDispCols + tC );
            }
        }

        // primary (surface) cell vertices (two passes: storage must be stable before pointers are taken)
        for ( uint tIv = 0; tIv < tNv; ++tIv )
        {
            mCellVertexStorage.push_back( Vertex_Proxy() );
        }
        for ( uint tIv = 0; tIv < tNv; ++tIv )
        {
            Vertex_Proxy &tV = mCellVertexStorage( tIv );
            tV.mVertexId     = (moris_id)mBundle.mCellConn( tIv );
            tV.mVertexInd    = (moris_index)tIv;
            tV.mOwner        = (moris_id)mBundle.mOwnerRank;
            tV.mVertexCoord.set_size( 1, tDim );
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                tV.mVertexCoord( tId ) = mPrimaryCoords( tId, tIv );
            }
            mCellVertexPtrs.push_back( &tV );
        }

        mPrimaryProxy.mId           = mBundle.mPrimaryCellId;
        mPrimaryProxy.mIndex        = mBundle.mOwnerCellIndex;
        mPrimaryProxy.mOwner        = (moris_id)mBundle.mOwnerRank;
        mPrimaryProxy.mVertices     = mCellVertexPtrs;
        mPrimaryProxy.mSpatialDim   = tDim;
        mPrimaryProxy.mGeometryType = (enum Geometry_Type)mBundle.mPrimGeomType;
        mPrimaryProxy.mInterpOrder  = Interpolation_Order::UNDEFINED;
        Cell_Info_Factory tPrimaryFactory;
        mPrimaryCellInfoOwner.reset( tPrimaryFactory.create_cell_info(
                (enum Geometry_Type)mBundle.mPrimGeomType, Interpolation_Order::LINEAR ) );
        mPrimaryProxy.mCellInfo = mPrimaryCellInfoOwner.get();
        mPrimaryProxy.set_mtk_cell_info( mPrimaryCellInfoOwner );
        mPrimaryProxy.mInterpOrder = Interpolation_Order::LINEAR;

        mPrimaryCells.clear();
        mPrimaryCells.push_back( static_cast< Cell const * >( &mPrimaryProxy ) );

        // interpolation cell vertices (reference coordinates shipped by owner; two-pass storage)
        for ( uint tIv = 0; tIv < tNip; ++tIv )
        {
            mIpVertexStorage.push_back( Vertex_Proxy() );
        }
        for ( uint tIv = 0; tIv < tNip; ++tIv )
        {
            Vertex_Proxy &tV = mIpVertexStorage( tIv );
            tV.mVertexId     = (moris_id)mBundle.mIpVertexIds( tIv );
            // Mapping-only callers may omit an IP mesh. FEM callers must bind actual
            // imported nodes, never reuse vertex ordinals as mesh node indices.
            tV.mVertexInd = gNoIndex;
            tV.mOwner     = (moris_id)mBundle.mOwnerRank;
            tV.mVertexCoord.set_size( 1, tDim );
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                tV.mVertexCoord( tId ) = mBundle.mIpVertexCoords( tIv * tDim + tId );
            }
            if ( aIPMesh != nullptr )
            {
                moris_index tLocal = aIPMesh->get_loc_entity_ind_from_entity_glb_id( tV.mVertexId, EntityRank::NODE );
                MORIS_ERROR( tLocal >= 0, "Remote contact interpolation node was not imported before solver initialization" );
                mIpVertexPtrs.push_back( &aIPMesh->get_mtk_vertex( tLocal ) );
            }
            else
            {
                mIpVertexPtrs.push_back( &tV );
            }
        }

        Cell_Info_Factory tInfoFactory;
        mIpCellInfoOwner.reset( tInfoFactory.create_cell_info(
                (enum Geometry_Type)mBundle.mGeomType,
                (enum Interpolation_Order)mBundle.mInterpOrder ) );

        mIpProxy.mId           = mBundle.mIpCellId;
        mIpProxy.mIndex        = mBundle.mIpCellIndex;
        mIpProxy.mOwner        = (moris_id)mBundle.mOwnerRank;
        mIpProxy.mVertices     = mIpVertexPtrs;
        mIpProxy.mSpatialDim   = tDim;
        mIpProxy.mGeometryType = (enum Geometry_Type)mBundle.mGeomType;
        mIpProxy.mInterpOrder  = (enum Interpolation_Order)mBundle.mInterpOrder;
        mIpProxy.mCellInfo     = mIpCellInfoOwner.get();
        mIpProxy.set_mtk_cell_info( mIpCellInfoOwner );
    }

    //------------------------------------------------------------------------------------------------

    void
    Standin_Side_Cluster::refresh( Standin_Bundle aBundle )
    {
        // called on every remap: same cell (registry key = supplying rank + mesh + owner-local cell index), so
        // connectivity and sizes are identical; only the deformed quantities change
        MORIS_ERROR( aBundle.mDim == mBundle.mDim && aBundle.mNumCellVerts == mBundle.mNumCellVerts
                             && aBundle.mNumFacetVerts == mBundle.mNumFacetVerts && aBundle.mNumIpVerts == mBundle.mNumIpVerts
                             && aBundle.mIpVertexIds.size() == mBundle.mIpVertexIds.size()
                             && std::equal( aBundle.mIpVertexIds.begin(), aBundle.mIpVertexIds.end(), mBundle.mIpVertexIds.begin() ),
                "Contact topology changed during remapping" );
        mBundle = std::move( aBundle );

        uint const tDim = mBundle.mDim;
        uint const tNv  = mBundle.mNumCellVerts;
        uint const tNip = mBundle.mNumIpVerts;
        mIpDisplacements.set_size( mBundle.mDispRows, mBundle.mDispCols );
        for ( uint tIv = 0; tIv < mBundle.mNumFacetVerts; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mCellCoords( tId, tIv ) = mBundle.mFacetCoords( tIv * tDim + tId );
            }
        }

        for ( uint tIv = 0; tIv < tNv; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mPrimaryCoords( tId, tIv ) = mBundle.mCellCoords( tIv * tDim + tId );
            }
        }

        for ( uint tIv = 0; tIv < mBundle.mNumFacetVerts; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mFacetLocalCoords( tIv, tId ) = mBundle.mFacetLocalCoords( tIv * tDim + tId );
            }
        }

        for ( uint tR = 0; tR < mBundle.mDispRows; ++tR )
        {
            for ( uint tC = 0; tC < mBundle.mDispCols; ++tC )
            {
                mIpDisplacements( tR, tC ) = mBundle.mIpDisplacements( tR * mBundle.mDispCols + tC );
            }
        }

        for ( uint tIv = 0; tIv < tNv; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mCellVertexStorage( tIv ).mVertexCoord( tId ) = mPrimaryCoords( tId, tIv );
            }
        }

        for ( uint tIv = 0; tIv < tNip; ++tIv )
        {
            for ( uint tId = 0; tId < tDim; ++tId )
            {
                mIpVertexStorage( tIv ).mVertexCoord( tId ) = mBundle.mIpVertexCoords( tIv * tDim + tId );
            }
        }
    }

    //------------------------------------------------------------------------------------------------

    Vector< moris::mtk::Cell const * > const &
    Standin_Side_Cluster::get_primary_cells_in_cluster( const mtk::Leader_Follower ) const
    {
        return mPrimaryCells;
    }

    moris::mtk::Cell const &
    Standin_Side_Cluster::get_interpolation_cell( const mtk::Leader_Follower ) const
    {
        return static_cast< Cell const & >( mIpProxy );
    }

    Vector< moris::mtk::Vertex const * >
    Standin_Side_Cluster::get_vertices_in_cluster( const mtk::Leader_Follower ) const
    {
        return mPrimaryProxy.get_geometric_vertices_on_side_ordinal( mBundle.mSideOrdinal );
    }

    Matrix< DDRMat >
    Standin_Side_Cluster::get_vertices_local_coordinates_wrt_interp_cell( const mtk::Leader_Follower ) const
    {
        return mFacetLocalCoords;
    }

    Matrix< DDRMat >
    Standin_Side_Cluster::get_vertex_local_coordinate_wrt_interp_cell(
            moris::mtk::Vertex const *aVertex,
            const mtk::Leader_Follower ) const
    {
        auto tSideVertices = get_vertices_in_cluster();
        for ( uint tIv = 0; tIv < tSideVertices.size(); ++tIv )
        {
            if ( tSideVertices( tIv ) == aVertex )
            {
                Matrix< DDRMat > tRow( 1, mBundle.mDim );
                for ( uint tId = 0; tId < mBundle.mDim; ++tId )
                {
                    tRow( tId ) = mFacetLocalCoords( tIv, tId );
                }
                return tRow;
            }
        }
        MORIS_ERROR( false, "Standin_Side_Cluster::get_vertex_local_coordinate_wrt_interp_cell - vertex not on stand-in" );
        return Matrix< DDRMat >();
    }

    moris_index
    Standin_Side_Cluster::get_dim_of_param_coord( const mtk::Leader_Follower ) const
    {
        return (moris_index)mBundle.mDim;
    }

    uint
    Standin_Side_Cluster::get_num_primary_cells() const
    {
        return 1;
    }

    Matrix< IndexMat >
    Standin_Side_Cluster::get_cell_side_ordinals( const mtk::Leader_Follower ) const
    {
        Matrix< IndexMat > tOrd( 1, 1, mBundle.mSideOrdinal );
        return tOrd;
    }

    moris_index
    Standin_Side_Cluster::get_cell_side_ordinal(
            moris::moris_index aCellIndexInCluster,
            const mtk::Leader_Follower ) const
    {
        MORIS_ASSERT( aCellIndexInCluster == 0, "Standin_Side_Cluster holds a single primary cell" );
        return mBundle.mSideOrdinal;
    }

    Matrix< DDRMat >
    Standin_Side_Cluster::get_cell_local_coords_on_side_wrt_interp_cell(
            moris::moris_index aLeaderClusterLocalIndex,
            const mtk::Leader_Follower ) const
    {
        MORIS_ASSERT( aLeaderClusterLocalIndex == 0, "Standin_Side_Cluster holds a single primary cell" );
        return mFacetLocalCoords;
    }

    //------------------------------------------------------------------------------------------------
    //  Reference measures are supplied by the owning cluster. Geometry derivatives
    //  require an additional owner-side exchange and remain unsupported.
    //------------------------------------------------------------------------------------------------

    real
    Standin_Side_Cluster::compute_cluster_cell_side_measure(
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        return mBundle.mClusterSideMeasure;
    }

    real
    Standin_Side_Cluster::compute_cluster_cell_measure(
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        return mBundle.mClusterCellMeasure;
    }

    Matrix< DDRMat >
    Standin_Side_Cluster::compute_cluster_ig_cell_measures(
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        Matrix< DDRMat > tM( 1, 1, mPrimaryProxy.compute_cell_measure() );
        return tM;
    }

    Matrix< DDRMat >
    Standin_Side_Cluster::compute_cluster_ig_cell_side_measures(
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        Matrix< DDRMat > tM( 1, 1, mPrimaryProxy.compute_cell_side_measure( mBundle.mSideOrdinal ) );
        return tM;
    }

    real
    Standin_Side_Cluster::compute_cluster_group_cell_measure(
            const moris_index,
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        return this->compute_cluster_cell_measure();
    }

    real
    Standin_Side_Cluster::compute_cluster_group_cell_side_measure(
            const moris_index,
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        return this->compute_cluster_cell_side_measure();
    }

    real
    Standin_Side_Cluster::compute_cluster_cell_measure_derivative(
            const Matrix< DDRMat > &,
            uint,
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        MORIS_ERROR( false, "Standin_Side_Cluster::compute_cluster_cell_measure_derivative - not implemented for stand-ins (stage-D work)" );
        return 0.0;
    }

    real
    Standin_Side_Cluster::compute_cluster_group_cell_measure_derivative(
            const moris_index,
            const Matrix< DDRMat > &,
            uint,
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        MORIS_ERROR( false, "Standin_Side_Cluster::compute_cluster_group_cell_measure_derivative - not implemented for stand-ins (stage-D work)" );
        return 0.0;
    }

    real
    Standin_Side_Cluster::compute_cluster_cell_side_measure_derivative(
            const Matrix< DDRMat > &,
            uint,
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        MORIS_ERROR( false, "Standin_Side_Cluster::compute_cluster_cell_side_measure_derivative - not implemented for stand-ins (stage-D work)" );
        return 0.0;
    }

    real
    Standin_Side_Cluster::compute_cluster_group_cell_side_measure_derivative(
            const moris_index,
            const Matrix< DDRMat > &,
            uint,
            const mtk::Primary_Void,
            const mtk::Leader_Follower ) const
    {
        MORIS_ERROR( false, "Standin_Side_Cluster::compute_cluster_group_cell_side_measure_derivative - not implemented for stand-ins (stage-D work)" );
        return 0.0;
    }
}    // namespace moris::mtk
