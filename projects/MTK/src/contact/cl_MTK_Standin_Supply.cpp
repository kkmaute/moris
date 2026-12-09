/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 */

#include "cl_Vector.hpp"
#include "cl_MTK_Standin_Supply.hpp"

#include "cl_MTK_Side_Set.hpp"
#include "cl_MTK_Cluster.hpp"
#include "cl_MTK_Cell.hpp"
#include "cl_MTK_Vertex.hpp"
#include "cl_MTK_Surface_Mesh.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Cell_Info_Factory.hpp"
#include "cl_Communication_Tools.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace moris::mtk
{

    namespace
    {
        template< typename IntegerType >
        real pack_contact_integer( IntegerType aValue )
        {
            real const tValue = static_cast< real >( aValue );
            MORIS_ERROR( static_cast< long double >( tValue ) == static_cast< long double >( aValue ),
                    "Contact bundle integer cannot be represented exactly in its communication buffer." );
            return tValue;
        }

        template< typename IntegerType >
        IntegerType unpack_contact_integer( real aValue )
        {
            MORIS_ERROR( std::isfinite( aValue ) && std::trunc( aValue ) == aValue
                                 && static_cast< long double >( aValue ) >= static_cast< long double >( std::numeric_limits< IntegerType >::lowest() )
                                 && static_cast< long double >( aValue ) <= static_cast< long double >( std::numeric_limits< IntegerType >::max() ),
                    "Contact bundle contains an invalid integer field." );
            return static_cast< IntegerType >( aValue );
        }

        // Rank-indexed buffers use MORIS peer communication. Self messages are
        // copied locally because communicate_vectors deliberately skips self.
        Vector< Vector< real > > exchange_contact_buffers(
                Vector< Vector< real > > const &aSendBuffers )
        {
            MORIS_ASSERT( aSendBuffers.size() == static_cast< uint >( par_size() ),
                    "Contact send buffers must be indexed by every rank." );
            Vector< Vector< real > > tReceived( par_size() );
            tReceived( par_rank() ) = aSendBuffers( par_rank() );
            if ( par_size() == 1 )
            {
                return tReceived;
            }

            Vector< moris_index >    tCommunicationList;
            Vector< Vector< real > > tSend;
            tCommunicationList.reserve( par_size() - 1 );
            tSend.reserve( par_size() - 1 );
            for ( moris_index tR = 0; tR < par_size(); ++tR )
            {
                if ( tR != par_rank() )
                {
                    tCommunicationList.push_back( tR );
                    tSend.push_back( aSendBuffers( tR ) );
                }
            }
            Vector< Vector< real > > tReceive;
            communicate_vectors( tCommunicationList, tSend, tReceive );
            for ( uint tI = 0; tI < tCommunicationList.size(); ++tI )
            {
                tReceived( tCommunicationList( tI ) ) = std::move( tReceive( tI ) );
            }
            return tReceived;
        }
    }    // namespace

    Vector< real >
    Standin_Bundle::pack() const
    {
        MORIS_ERROR( ( mDim == 2 || mDim == 3 )
                             && mCellConn.size() == mNumCellVerts
                             && mCellCoords.size() == static_cast< size_t >( mDim ) * mNumCellVerts
                             && mFacetLocalCoords.size() == static_cast< size_t >( mNumFacetVerts ) * mDim
                             && mFacetCoords.size() == static_cast< size_t >( mDim ) * mNumFacetVerts
                             && mIpVertexIds.size() == mNumIpVerts
                             && mIpVertexCoords.size() == static_cast< size_t >( mDim ) * mNumIpVerts
                             && mIpDisplacements.size() == static_cast< size_t >( mDispRows ) * mDispCols,
                "Contact bundle sizes do not match their metadata." );
        Vector< real > tBuf;
        tBuf.reserve( 19 + mFacetCoords.size() + mIpVertexIds.size() + mCellConn.size() + mCellCoords.size() + mFacetLocalCoords.size() + mIpVertexCoords.size() + mIpDisplacements.size() );

        tBuf.push_back( pack_contact_integer( mOwnerRank ) );
        tBuf.push_back( pack_contact_integer( mRequesterRank ) );
        tBuf.push_back( pack_contact_integer( mMeshIndex ) );
        tBuf.push_back( pack_contact_integer( mOwnerCellIndex ) );
        tBuf.push_back( pack_contact_integer( mPrimaryCellId ) );
        tBuf.push_back( pack_contact_integer( mIpCellId ) );
        tBuf.push_back( pack_contact_integer( mSideOrdinal ) );
        tBuf.push_back( pack_contact_integer( mIpCellIndex ) );
        tBuf.push_back( pack_contact_integer( mGeomType ) );
        tBuf.push_back( pack_contact_integer( mPrimGeomType ) );
        tBuf.push_back( pack_contact_integer( mInterpOrder ) );
        tBuf.push_back( pack_contact_integer( mDim ) );
        tBuf.push_back( pack_contact_integer( mNumCellVerts ) );
        tBuf.push_back( pack_contact_integer( mNumFacetVerts ) );
        tBuf.push_back( pack_contact_integer( mNumIpVerts ) );
        tBuf.push_back( pack_contact_integer( mDispRows ) );
        tBuf.push_back( pack_contact_integer( mDispCols ) );
        tBuf.push_back( mClusterCellMeasure );
        tBuf.push_back( mClusterSideMeasure );

        tBuf.insert( tBuf.size(), mCellConn.begin(), mCellConn.end() );
        tBuf.insert( tBuf.size(), mCellCoords.begin(), mCellCoords.end() );
        tBuf.insert( tBuf.size(), mFacetLocalCoords.begin(), mFacetLocalCoords.end() );
        tBuf.insert( tBuf.size(), mFacetCoords.begin(), mFacetCoords.end() );
        tBuf.insert( tBuf.size(), mIpVertexIds.begin(), mIpVertexIds.end() );
        tBuf.insert( tBuf.size(), mIpVertexCoords.begin(), mIpVertexCoords.end() );
        tBuf.insert( tBuf.size(), mIpDisplacements.begin(), mIpDisplacements.end() );

        return tBuf;
    }

    Standin_Bundle
    Standin_Bundle::unpack( Vector< real > const &aBuffer, size_t &aPos )
    {
        MORIS_ERROR( aPos <= aBuffer.size() && aBuffer.size() - aPos >= 19, "Truncated contact bundle header" );
        Standin_Bundle tB;
        tB.mOwnerRank          = unpack_contact_integer< moris_index >( aBuffer( aPos++ ) );
        tB.mRequesterRank      = unpack_contact_integer< moris_index >( aBuffer( aPos++ ) );
        tB.mMeshIndex          = unpack_contact_integer< moris_index >( aBuffer( aPos++ ) );
        tB.mOwnerCellIndex     = unpack_contact_integer< moris_index >( aBuffer( aPos++ ) );
        tB.mPrimaryCellId      = unpack_contact_integer< moris_id >( aBuffer( aPos++ ) );
        tB.mIpCellId           = unpack_contact_integer< moris_id >( aBuffer( aPos++ ) );
        tB.mSideOrdinal        = unpack_contact_integer< moris_index >( aBuffer( aPos++ ) );
        tB.mIpCellIndex        = unpack_contact_integer< moris_index >( aBuffer( aPos++ ) );
        tB.mGeomType           = unpack_contact_integer< int >( aBuffer( aPos++ ) );
        tB.mPrimGeomType       = unpack_contact_integer< int >( aBuffer( aPos++ ) );
        tB.mInterpOrder        = unpack_contact_integer< int >( aBuffer( aPos++ ) );
        tB.mDim                = unpack_contact_integer< uint >( aBuffer( aPos++ ) );
        tB.mNumCellVerts       = unpack_contact_integer< uint >( aBuffer( aPos++ ) );
        tB.mNumFacetVerts      = unpack_contact_integer< uint >( aBuffer( aPos++ ) );
        tB.mNumIpVerts         = unpack_contact_integer< uint >( aBuffer( aPos++ ) );
        tB.mDispRows           = unpack_contact_integer< uint >( aBuffer( aPos++ ) );
        tB.mDispCols           = unpack_contact_integer< uint >( aBuffer( aPos++ ) );
        tB.mClusterCellMeasure = aBuffer( aPos++ );
        tB.mClusterSideMeasure = aBuffer( aPos++ );

        MORIS_ERROR( tB.mDim == 2 || tB.mDim == 3, "Contact bundle dimension must be two or three." );
        auto tCopyBlock = [ & ]( Vector< real > &aBlock, size_t aSize ) {
            MORIS_ERROR( aPos <= aBuffer.size() && aSize <= aBuffer.size() - aPos, "Truncated contact bundle data" );
            aBlock.resize( aSize );
            std::copy( aBuffer.begin() + aPos, aBuffer.begin() + aPos + aSize, aBlock.begin() );
            aPos += aSize;
        };

        tCopyBlock( tB.mCellConn, tB.mNumCellVerts );
        tCopyBlock( tB.mCellCoords, (size_t)tB.mDim * tB.mNumCellVerts );
        tCopyBlock( tB.mFacetLocalCoords, (size_t)tB.mNumFacetVerts * tB.mDim );
        tCopyBlock( tB.mFacetCoords, (size_t)tB.mDim * tB.mNumFacetVerts );
        tCopyBlock( tB.mIpVertexIds, tB.mNumIpVerts );
        tCopyBlock( tB.mIpVertexCoords, (size_t)tB.mDim * tB.mNumIpVerts );
        tCopyBlock( tB.mIpDisplacements, (size_t)tB.mDispRows * tB.mDispCols );

        return tB;
    }

    //------------------------------------------------------------------------------------------------

    Vector< Standin_Bundle >
    Contact_Standin_Supply::build_bundles(
            Vector< Standin_Bundle > const   &aRequests,
            Vector< Side_Set const * > const &aSideSets,
            Vector< Surface_Mesh > const     &aSurfaceMeshes )
    {
        Vector< Standin_Bundle > tBundles;

        for ( auto const &tReq : aRequests )
        {
            // Resolve on the supplying rank; owner-local IG indices are not
            // MPI-global IDs. Missing surfaces/cells produce no response.
            if ( tReq.mMeshIndex < 0
                    || tReq.mMeshIndex >= (moris_index)aSideSets.size()
                    || tReq.mMeshIndex >= (moris_index)aSurfaceMeshes.size()
                    || aSideSets( tReq.mMeshIndex ) == nullptr )
            {
                continue;
            }
            const Side_Set *tSideSet = aSideSets( tReq.mMeshIndex );
            auto const     &tSurface = aSurfaceMeshes( tReq.mMeshIndex );
            if ( !tSurface.has_cell( tReq.mOwnerCellIndex ) )
            {
                continue;
            }
            moris_index const   tSurfaceCellIndex = tSurface.get_local_cell_index( tReq.mOwnerCellIndex );
            moris_index const   tClusterIndex     = tSurface.get_cluster_of_cell( tSurfaceCellIndex );
            const mtk::Cluster *tCluster          = tSideSet->get_clusters_by_index( tClusterIndex );
            moris_index const   tLocalIndex       = tSurface.get_cluster_local_cell_index( tSurfaceCellIndex );
            MORIS_ASSERT( tCluster != nullptr && tLocalIndex >= 0
                                  && tLocalIndex < (moris_index)tCluster->get_num_primary_cells()
                                  && tCluster->get_primary_cells_in_cluster()( tLocalIndex )->get_index() == tReq.mOwnerCellIndex,
                    "Contact_Standin_Supply::build_bundles - cached owner-cell membership is invalid" );

            // primary (surface) cell data
            const mtk::Cell &tPrimaryCell = *( tCluster->get_primary_cells_in_cluster( mtk::Leader_Follower::LEADER )( tLocalIndex ) );

            Standin_Bundle tB;
            tB.mOwnerRank          = tReq.mOwnerRank;
            tB.mRequesterRank      = tReq.mRequesterRank;
            tB.mMeshIndex          = tReq.mMeshIndex;
            tB.mOwnerCellIndex     = tReq.mOwnerCellIndex;
            tB.mPrimGeomType       = (int)tPrimaryCell.get_geometry_type();
            tB.mPrimaryCellId      = tPrimaryCell.get_id();
            tB.mClusterCellMeasure = tCluster->compute_cluster_cell_measure();
            tB.mClusterSideMeasure = tCluster->compute_cluster_cell_side_measure();

            // side ordinal within cluster
            tB.mSideOrdinal       = gNoIndex;
            const auto &tSideOrds = tCluster->get_cell_side_ordinals();
            if ( tLocalIndex < (moris_index)tSideOrds.numel() )
            {
                tB.mSideOrdinal = tSideOrds( tLocalIndex );
            }

            // cell connectivity + coordinates (mirrors Surface_Mesh::get_vertex_coordinates_of_cell)
            auto tCellVerts  = tPrimaryCell.get_vertex_pointers();
            tB.mNumCellVerts = tCellVerts.size();
            tB.mDim          = tCellVerts( 0 )->get_coords().numel();
            tB.mCellConn.resize( tB.mNumCellVerts );
            tB.mCellCoords.resize( (size_t)tB.mDim * tB.mNumCellVerts );
            for ( uint tIv = 0; tIv < tB.mNumCellVerts; ++tIv )
            {
                tB.mCellConn( tIv ) = pack_contact_integer( tCellVerts( tIv )->get_id() );
                const auto &tC      = tCellVerts( tIv )->get_coords();
                for ( uint tId = 0; tId < tB.mDim; ++tId )
                {
                    tB.mCellCoords( tIv * tB.mDim + tId ) = tC( tId );
                }
            }

            // facet local coordinates wrt interpolation cell (rows = nodes, cols = parametric dims)
            const auto &tLoc  = tCluster->get_cell_local_coords_on_side_wrt_interp_cell( tLocalIndex );
            tB.mNumFacetVerts = tLoc.n_rows();
            MORIS_ERROR( tLoc.n_cols() == tB.mDim, "Contact facet coordinate dimension mismatch" );
            tB.mFacetLocalCoords.resize( (size_t)tB.mNumFacetVerts * tB.mDim );
            for ( uint tIv = 0; tIv < tB.mNumFacetVerts; ++tIv )
            {
                for ( uint tId = 0; tId < tB.mDim; ++tId )
                {
                    tB.mFacetLocalCoords( tIv * tB.mDim + tId ) = tLoc( tIv, tId );
                }
            }

            // Match Surface_Mesh exactly: side vertices in side-ordinal order,
            // with the current deformation, rather than all vertices of the IG cell.
            auto tFacet = tSurface.get_vertex_coordinates_of_cell( tSurfaceCellIndex );
            MORIS_ERROR( tFacet.n_cols() == tB.mNumFacetVerts, "Contact facet vertex count mismatch" );
            tB.mFacetCoords.resize( (size_t)tB.mDim * tB.mNumFacetVerts );
            for ( uint tIv = 0; tIv < tB.mNumFacetVerts; ++tIv )
            {
                for ( uint tId = 0; tId < tB.mDim; ++tId )
                {
                    tB.mFacetCoords( tIv * tB.mDim + tId ) = tFacet( tId, tIv );
                }
            }

            // interpolation cell data
            const mtk::Cell &tIpCell = tCluster->get_interpolation_cell();
            tB.mIpCellIndex          = tIpCell.get_index();
            tB.mIpCellId             = tIpCell.get_id();
            tB.mGeomType             = (int)tIpCell.get_geometry_type();
            tB.mInterpOrder          = (int)tIpCell.get_cell_info()->get_cell_interpolation_order();

            auto tIpVerts  = tIpCell.get_vertex_pointers();
            tB.mNumIpVerts = tIpVerts.size();
            tB.mIpVertexIds.resize( tB.mNumIpVerts );
            tB.mIpVertexCoords.resize( (size_t)tB.mDim * tB.mNumIpVerts );
            for ( uint tIv = 0; tIv < tB.mNumIpVerts; ++tIv )
            {
                tB.mIpVertexIds( tIv ) = pack_contact_integer( tIpVerts( tIv )->get_id() );
                const auto &tC         = tIpVerts( tIv )->get_coords();
                for ( uint tId = 0; tId < tB.mDim; ++tId )
                {
                    tB.mIpVertexCoords( tIv * tB.mDim + tId ) = tC( tId );
                }
            }

            // IP element displacements (stage C data piggyback); zeros if absent (mirrors consumer fallback)
            auto             tIpLoc = tIpCell.get_cell_info();
            Matrix< DDRMat > tIpLocCoords;
            tIpLoc->get_loc_coords_of_cell( tIpLocCoords );
            tB.mDispRows = tIpLocCoords.n_rows();
            tB.mDispCols = tIpLocCoords.n_cols();

            tB.mIpDisplacements.assign( (size_t)tB.mDispRows * tB.mDispCols, 0.0 );
            if ( tReq.mMeshIndex < (moris_index)aSurfaceMeshes.size() )
            {
                const auto &tDispMap = aSurfaceMeshes( tReq.mMeshIndex ).mIPElementDisplacements;
                auto        tIt      = tDispMap.find( tB.mIpCellIndex );
                if ( tIt != tDispMap.end() )
                {
                    const auto &tD = tIt->second;
                    tB.mDispRows   = tD.n_rows();
                    tB.mDispCols   = tD.n_cols();
                    tB.mIpDisplacements.resize( (size_t)tB.mDispRows * tB.mDispCols );
                    for ( uint tR = 0; tR < tD.n_rows(); ++tR )
                    {
                        for ( uint tC = 0; tC < tD.n_cols(); ++tC )
                        {
                            tB.mIpDisplacements( tR * tD.n_cols() + tC ) = tD( tR, tC );
                        }
                    }
                }
            }

            tBundles.push_back( std::move( tB ) );
        }

        return tBundles;
    }

    //------------------------------------------------------------------------------------------------

    Vector< Standin_Bundle >
    Contact_Standin_Supply::exchange(
            Vector< Standin_Bundle > const   &aRequests,
            Vector< Side_Set const * > const &aSideSets,
            Vector< Surface_Mesh > const     &aSurfaceMeshes )
    {
        // Every rank participates, including ranks with no outgoing requests.
        // Request record: [owner, mesh, owner-local cell index, requester].
        Vector< Vector< real > > tRequestsToSend( par_size() );
        for ( auto const &tR : aRequests )
        {
            MORIS_ERROR( tR.mOwnerRank >= 0 && tR.mOwnerRank < par_size(),
                    "Contact request has an invalid owner rank" );
            MORIS_ERROR( tR.mRequesterRank == par_rank(), "Contact request must identify the sending rank." );
            auto &tBlock = tRequestsToSend( tR.mOwnerRank );
            tBlock.push_back( pack_contact_integer( tR.mOwnerRank ) );
            tBlock.push_back( pack_contact_integer( tR.mMeshIndex ) );
            tBlock.push_back( pack_contact_integer( tR.mOwnerCellIndex ) );
            tBlock.push_back( pack_contact_integer( tR.mRequesterRank ) );
        }
        auto tReceivedRequests = exchange_contact_buffers( tRequestsToSend );

        Vector< Standin_Bundle > tOwnRequests;
        for ( auto const &tBuffer : tReceivedRequests )
        {
            MORIS_ERROR( tBuffer.size() % 4 == 0, "Truncated contact request record" );
            for ( size_t tI = 0; tI < tBuffer.size(); tI += 4 )
            {
                Standin_Bundle tQ;
                tQ.mOwnerRank      = unpack_contact_integer< moris_index >( tBuffer( tI ) );
                tQ.mMeshIndex      = unpack_contact_integer< moris_index >( tBuffer( tI + 1 ) );
                tQ.mOwnerCellIndex = unpack_contact_integer< moris_index >( tBuffer( tI + 2 ) );
                tQ.mRequesterRank  = unpack_contact_integer< moris_index >( tBuffer( tI + 3 ) );
                tOwnRequests.push_back( tQ );
            }
        }

        auto                     tBuilt = build_bundles( tOwnRequests, aSideSets, aSurfaceMeshes );
        Vector< Vector< real > > tResponsesToSend( par_size() );
        for ( auto const &tB : tBuilt )
        {
            MORIS_ERROR( tB.mRequesterRank >= 0 && tB.mRequesterRank < par_size(),
                    "Contact response has an invalid requester rank" );
            auto  tPacked = tB.pack();
            auto &tBlock  = tResponsesToSend( tB.mRequesterRank ).data();
            tBlock.insert( tBlock.end(), tPacked.begin(), tPacked.end() );
        }
        auto tReceivedResponses = exchange_contact_buffers( tResponsesToSend );

        Vector< Standin_Bundle > tResult;
        for ( auto const &tBuffer : tReceivedResponses )
        {
            size_t tPos = 0;
            while ( tPos < tBuffer.size() )
            {
                tResult.push_back( Standin_Bundle::unpack( tBuffer, tPos ) );
            }
        }

        return tResult;
    }
}    // namespace moris::mtk
