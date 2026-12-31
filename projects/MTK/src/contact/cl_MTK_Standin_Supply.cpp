/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_Standin_Supply.cpp
 *
 */

#include "cl_MTK_Standin_Supply.hpp"

#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Cell.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Cluster.hpp"
#include "cl_MTK_Integration_Surface_Mesh.hpp"
#include "cl_MTK_Vertex.hpp"
#include "fn_trans.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace moris::mtk
{
    namespace
    {
        // number of scalar entries in front of the variable-size blocks of a packed bundle
        constexpr size_t gBundleHeaderSize = 18;

        // number of entries of a packed facet request
        constexpr size_t gRequestSize = 4;

        //------------------------------------------------------------------------------------------------

        template< typename Integer >
        real pack_integer( Integer aValue )
        {
            const real tValue = static_cast< real >( aValue );
            MORIS_ERROR( static_cast< long double >( tValue ) == static_cast< long double >( aValue ),
                    "Contact bundle integer cannot be represented exactly in its communication buffer." );
            return tValue;
        }

        //------------------------------------------------------------------------------------------------

        template< typename Integer >
        Integer unpack_integer( real aValue )
        {
            MORIS_ERROR( std::isfinite( aValue ) && std::trunc( aValue ) == aValue
                                 && static_cast< long double >( aValue ) >= static_cast< long double >( std::numeric_limits< Integer >::lowest() )
                                 && static_cast< long double >( aValue ) <= static_cast< long double >( std::numeric_limits< Integer >::max() ),
                    "Contact bundle contains an invalid integer field." );
            return static_cast< Integer >( aValue );
        }

        //------------------------------------------------------------------------------------------------

        /// Append the rows of a matrix one after the other.
        void append_rows( Vector< real > &aBuffer, Matrix< DDRMat > const &aMatrix )
        {
            for ( uint iRow = 0; iRow < aMatrix.n_rows(); ++iRow )
            {
                for ( uint iCol = 0; iCol < aMatrix.n_cols(); ++iCol )
                {
                    aBuffer.push_back( aMatrix( iRow, iCol ) );
                }
            }
        }

        //------------------------------------------------------------------------------------------------

        /// Exchange one buffer with every rank; the buffers are indexed by rank. Collective.
        Vector< Vector< real > > exchange_buffers( Vector< Vector< real > > const &aSendBuffers )
        {
            Vector< Vector< real > > tReceived( par_size() );

            // communicate_vectors skips the own rank, so its buffer is copied
            tReceived( par_rank() ) = aSendBuffers( par_rank() );
            if ( par_size() == 1 )
            {
                return tReceived;
            }

            Vector< moris_index >    tCommunicationList;
            Vector< Vector< real > > tSend;
            for ( moris_index iRank = 0; iRank < par_size(); ++iRank )
            {
                if ( iRank != par_rank() )
                {
                    tCommunicationList.push_back( iRank );
                    tSend.push_back( aSendBuffers( iRank ) );
                }
            }

            Vector< Vector< real > > tReceive;
            communicate_vectors( tCommunicationList, tSend, tReceive );

            for ( uint iNeighbor = 0; iNeighbor < tCommunicationList.size(); ++iNeighbor )
            {
                tReceived( tCommunicationList( iNeighbor ) ) = tReceive( iNeighbor );
            }
            return tReceived;
        }
    }    // namespace

    //----------------------------------------------------------------------------------------------------

    Vector< real > Standin_Bundle::pack() const
    {
        MORIS_ERROR( ( mDim == 2 || mDim == 3 )
                             && mCellVertexIds.size() == mNumCellVertices
                             && mCellCoords.size() == mDim * mNumCellVertices
                             && mFacetLocalCoords.size() == mDim * mNumFacetVertices
                             && mFacetCoords.size() == mDim * mNumFacetVertices
                             && mIpVertexIds.size() == mNumIpVertices
                             && mIpVertexCoords.size() == mDim * mNumIpVertices
                             && mIpDisplacements.size() == mDisplacementRows * mDisplacementCols,
                "Contact bundle sizes do not match their metadata." );

        // scalar entries; the order has to match unpack()
        Vector< real > tBuffer = {
            pack_integer( mOwnerRank ),
            pack_integer( mRequesterRank ),
            pack_integer( mMeshIndex ),
            pack_integer( mOwnerFacetIndex ),
            pack_integer( mPrimaryCellId ),
            pack_integer( mIpCellId ),
            pack_integer( mSideOrdinal ),
            pack_integer( mPrimaryGeometry ),
            pack_integer( mIpGeometry ),
            pack_integer( mIpOrder ),
            pack_integer( mDim ),
            pack_integer( mNumCellVertices ),
            pack_integer( mNumFacetVertices ),
            pack_integer( mNumIpVertices ),
            pack_integer( mDisplacementRows ),
            pack_integer( mDisplacementCols ),
            mClusterCellMeasure,
            mClusterSideMeasure
        };

        // variable-size blocks
        for ( Vector< real > const *tBlock : { &mCellVertexIds, &mCellCoords, &mFacetLocalCoords, &mFacetCoords, &mIpVertexIds, &mIpVertexCoords, &mIpDisplacements } )
        {
            tBuffer.append( *tBlock );
        }
        return tBuffer;
    }

    //----------------------------------------------------------------------------------------------------

    Standin_Bundle Standin_Bundle::unpack( Vector< real > const &aBuffer, size_t &aPosition )
    {
        MORIS_ERROR( aPosition <= aBuffer.size() && aBuffer.size() - aPosition >= gBundleHeaderSize,
                "Truncated contact bundle header." );

        // scalar entries; the order has to match pack()
        Standin_Bundle tBundle;
        tBundle.mOwnerRank          = unpack_integer< moris_index >( aBuffer( aPosition++ ) );
        tBundle.mRequesterRank      = unpack_integer< moris_index >( aBuffer( aPosition++ ) );
        tBundle.mMeshIndex          = unpack_integer< moris_index >( aBuffer( aPosition++ ) );
        tBundle.mOwnerFacetIndex    = unpack_integer< moris_index >( aBuffer( aPosition++ ) );
        tBundle.mPrimaryCellId      = unpack_integer< moris_id >( aBuffer( aPosition++ ) );
        tBundle.mIpCellId           = unpack_integer< moris_id >( aBuffer( aPosition++ ) );
        tBundle.mSideOrdinal        = unpack_integer< moris_index >( aBuffer( aPosition++ ) );
        tBundle.mPrimaryGeometry    = unpack_integer< sint >( aBuffer( aPosition++ ) );
        tBundle.mIpGeometry         = unpack_integer< sint >( aBuffer( aPosition++ ) );
        tBundle.mIpOrder            = unpack_integer< sint >( aBuffer( aPosition++ ) );
        tBundle.mDim                = unpack_integer< uint >( aBuffer( aPosition++ ) );
        tBundle.mNumCellVertices    = unpack_integer< uint >( aBuffer( aPosition++ ) );
        tBundle.mNumFacetVertices   = unpack_integer< uint >( aBuffer( aPosition++ ) );
        tBundle.mNumIpVertices      = unpack_integer< uint >( aBuffer( aPosition++ ) );
        tBundle.mDisplacementRows   = unpack_integer< uint >( aBuffer( aPosition++ ) );
        tBundle.mDisplacementCols   = unpack_integer< uint >( aBuffer( aPosition++ ) );
        tBundle.mClusterCellMeasure = aBuffer( aPosition++ );
        tBundle.mClusterSideMeasure = aBuffer( aPosition++ );

        MORIS_ERROR( tBundle.mDim == 2 || tBundle.mDim == 3, "Contact bundle dimension must be two or three." );

        // variable-size blocks
        auto tReadBlock = [ & ]( Vector< real > &aBlock, size_t aSize ) {
            MORIS_ERROR( aSize <= aBuffer.size() - aPosition, "Truncated contact bundle data." );
            aBlock.resize( aSize );
            std::copy( aBuffer.begin() + aPosition, aBuffer.begin() + aPosition + aSize, aBlock.begin() );
            aPosition += aSize;
        };

        const size_t tDim = tBundle.mDim;
        tReadBlock( tBundle.mCellVertexIds, tBundle.mNumCellVertices );
        tReadBlock( tBundle.mCellCoords, tDim * tBundle.mNumCellVertices );
        tReadBlock( tBundle.mFacetLocalCoords, tDim * tBundle.mNumFacetVertices );
        tReadBlock( tBundle.mFacetCoords, tDim * tBundle.mNumFacetVertices );
        tReadBlock( tBundle.mIpVertexIds, tBundle.mNumIpVertices );
        tReadBlock( tBundle.mIpVertexCoords, tDim * tBundle.mNumIpVertices );
        tReadBlock( tBundle.mIpDisplacements, static_cast< size_t >( tBundle.mDisplacementRows ) * tBundle.mDisplacementCols );

        return tBundle;
    }

    //----------------------------------------------------------------------------------------------------

    Standin_Bundle Contact_Standin_Supply::build_bundle(
            Standin_Bundle const                     &aRequest,
            Vector< Integration_Surface_Mesh > const &aSurfaceMeshes )
    {
        // locate the facet; the requester received its indices from this rank
        MORIS_ERROR( aRequest.mMeshIndex >= 0 && aRequest.mMeshIndex < static_cast< moris_index >( aSurfaceMeshes.size() ),
                "Contact_Standin_Supply::build_bundle - unknown surface mesh %d.",
                aRequest.mMeshIndex );
        Integration_Surface_Mesh const &tSurfaceMesh = aSurfaceMeshes( aRequest.mMeshIndex );

        const moris_index tFacet = aRequest.mOwnerFacetIndex;
        MORIS_ERROR( tFacet >= 0 && tFacet < static_cast< moris_index >( tSurfaceMesh.get_number_of_facets() ),
                "Contact_Standin_Supply::build_bundle - unknown facet %d.",
                tFacet );

        Cluster const &tCluster     = *tSurfaceMesh.get_facet_cluster( tFacet );
        const uint     tLocalIndex  = tSurfaceMesh.get_facet_cluster_local_index( tFacet );
        Cell const    &tPrimaryCell = *tCluster.get_primary_cells_in_cluster()( tLocalIndex );
        Cell const    &tIpCell      = tCluster.get_interpolation_cell();

        Standin_Bundle tBundle;
        tBundle.mOwnerRank       = par_rank();
        tBundle.mRequesterRank   = aRequest.mRequesterRank;
        tBundle.mMeshIndex       = aRequest.mMeshIndex;
        tBundle.mOwnerFacetIndex = tFacet;

        // integration cell
        tBundle.mPrimaryCellId   = tPrimaryCell.get_id();
        tBundle.mPrimaryGeometry = static_cast< sint >( tPrimaryCell.get_geometry_type() );
        tBundle.mSideOrdinal     = tCluster.get_cell_side_ordinals()( tLocalIndex );

        const Vector< Vertex * > tCellVertices = tPrimaryCell.get_vertex_pointers();
        tBundle.mNumCellVertices               = tCellVertices.size();
        for ( Vertex const *tVertex : tCellVertices )
        {
            const Matrix< DDRMat > tCoords = tVertex->get_coords();
            tBundle.mDim                   = tCoords.numel();
            tBundle.mCellVertexIds.push_back( pack_integer( tVertex->get_id() ) );
            append_rows( tBundle.mCellCoords, tCoords );
        }

        // facet in the parameter space of the interpolation cell; one row per vertex
        const Matrix< DDRMat > tFacetLocalCoords = tCluster.get_cell_local_coords_on_side_wrt_interp_cell( tLocalIndex );
        tBundle.mNumFacetVertices                = tFacetLocalCoords.n_rows();
        append_rows( tBundle.mFacetLocalCoords, tFacetLocalCoords );

        // facet in the deformed configuration; one column per vertex
        append_rows( tBundle.mFacetCoords, trans( tSurfaceMesh.get_all_vertex_coordinates_of_facet( tFacet ) ) );

        // interpolation cell
        tBundle.mIpCellId   = tIpCell.get_id();
        tBundle.mIpGeometry = static_cast< sint >( tIpCell.get_geometry_type() );
        tBundle.mIpOrder    = static_cast< sint >( tIpCell.get_cell_info()->get_cell_interpolation_order() );

        const Vector< Vertex * > tIpVertices = tIpCell.get_vertex_pointers();
        tBundle.mNumIpVertices               = tIpVertices.size();
        for ( Vertex const *tVertex : tIpVertices )
        {
            tBundle.mIpVertexIds.push_back( pack_integer( tVertex->get_id() ) );
            append_rows( tBundle.mIpVertexCoords, tVertex->get_coords() );
        }

        // displacements of the interpolation cell; zero before the first displacement update
        Matrix< DDRMat > tDisplacements( tBundle.mNumIpVertices, tBundle.mDim, 0.0 );
        auto const      &tDisplacementMap = tSurfaceMesh.get_ip_element_displacement();
        const auto       tEntry           = tDisplacementMap.find( tIpCell.get_index() );
        if ( tEntry != tDisplacementMap.end() )
        {
            tDisplacements = tEntry->second;
        }
        tBundle.mDisplacementRows = tDisplacements.n_rows();
        tBundle.mDisplacementCols = tDisplacements.n_cols();
        append_rows( tBundle.mIpDisplacements, tDisplacements );

        // measures of the complete cluster, which the requester cannot compute from a single facet
        tBundle.mClusterCellMeasure = tCluster.compute_cluster_cell_measure();
        tBundle.mClusterSideMeasure = tCluster.compute_cluster_cell_side_measure();

        return tBundle;
    }

    //----------------------------------------------------------------------------------------------------

    Vector< Standin_Bundle > Contact_Standin_Supply::exchange(
            Vector< Standin_Bundle > const           &aRequests,
            Vector< Integration_Surface_Mesh > const &aSurfaceMeshes )
    {
        // send every request to the owner of the facet
        Vector< Vector< real > > tRequestBuffers( par_size() );
        for ( Standin_Bundle const &tRequest : aRequests )
        {
            MORIS_ERROR( tRequest.mOwnerRank >= 0 && tRequest.mOwnerRank < par_size(),
                    "Contact_Standin_Supply::exchange - invalid owner rank %d.",
                    tRequest.mOwnerRank );

            Vector< real > &tBuffer = tRequestBuffers( tRequest.mOwnerRank );
            tBuffer.push_back( pack_integer( tRequest.mOwnerRank ) );
            tBuffer.push_back( pack_integer( par_rank() ) );
            tBuffer.push_back( pack_integer( tRequest.mMeshIndex ) );
            tBuffer.push_back( pack_integer( tRequest.mOwnerFacetIndex ) );
        }
        const Vector< Vector< real > > tReceivedRequests = exchange_buffers( tRequestBuffers );

        // answer the requests of the other ranks
        Vector< Vector< real > > tResponseBuffers( par_size() );
        for ( Vector< real > const &tBuffer : tReceivedRequests )
        {
            MORIS_ERROR( tBuffer.size() % gRequestSize == 0, "Truncated contact request." );
            for ( size_t iEntry = 0; iEntry < tBuffer.size(); iEntry += gRequestSize )
            {
                Standin_Bundle tRequest;
                tRequest.mOwnerRank       = unpack_integer< moris_index >( tBuffer( iEntry ) );
                tRequest.mRequesterRank   = unpack_integer< moris_index >( tBuffer( iEntry + 1 ) );
                tRequest.mMeshIndex       = unpack_integer< moris_index >( tBuffer( iEntry + 2 ) );
                tRequest.mOwnerFacetIndex = unpack_integer< moris_index >( tBuffer( iEntry + 3 ) );

                tResponseBuffers( tRequest.mRequesterRank ).append( build_bundle( tRequest, aSurfaceMeshes ).pack() );
            }
        }
        const Vector< Vector< real > > tReceivedResponses = exchange_buffers( tResponseBuffers );

        // unpack the requested facets
        Vector< Standin_Bundle > tBundles;
        for ( Vector< real > const &tBuffer : tReceivedResponses )
        {
            size_t tPosition = 0;
            while ( tPosition < tBuffer.size() )
            {
                tBundles.push_back( Standin_Bundle::unpack( tBuffer, tPosition ) );
            }
        }
        MORIS_ERROR( tBundles.size() == aRequests.size(), "Contact_Standin_Supply::exchange - incomplete response." );

        return tBundles;
    }
}    // namespace moris::mtk
