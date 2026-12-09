/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_MTK_Mesh_DataBase_IP.cpp
 *
 */

#include "cl_MTK_Mesh_DataBase_IP.hpp"
#include "cl_MTK_Vertex_DataBase.hpp"
#include "cl_MTK_Vertex_Interpolation_DataBase.hpp"
#include "cl_MTK_Cell_DataBase.hpp"
#include "cl_MTK_Cell_Info_Factory.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_Tracer.hpp"
#include "cl_MTK_Contact_Ghost_Vertex.hpp"
#include "cl_Communication_Tools.hpp"
#include <set>
#include <cstring>

namespace moris::mtk
{

    void Interpolation_Mesh_DataBase_IP::import_contact_vertices( Vector< Vertex const * > const & aVertices )
    {
        if ( par_size() == 1 )
        {
            return;
        }
        // Replicate the potential contact interpolation nodes once, before solver maps
        // are constructed. This keeps the overlap fixed when contact pairs change.
        Vector< char > tLocal;
        auto           tAppend = [ & ]( auto aValue ) {
            auto const * tBytes = reinterpret_cast< char const * >( &aValue );
            tLocal.insert( tLocal.size(), tBytes, tBytes + sizeof( aValue ) );
        };
        Matrix< IdMat > tLocalIds( aVertices.size(), 1 );
        for ( uint tI = 0; tI < aVertices.size(); ++tI )
        {
            tLocalIds( tI ) = aVertices( tI )->get_id();
        }
        Vector< Matrix< IdMat > > tGatheredIds;
        gatherv_mats( tLocalIds, tGatheredIds );
        tGatheredIds.resize( par_size() );
        std::set< moris_id > tWanted;
        for ( moris_index tR = 0; tR < par_size(); ++tR )
        {
            broadcast_mat( tGatheredIds( tR ), 0 );
            for ( uint tI = 0; tI < tGatheredIds( tR ).numel(); ++tI )
            {
                tWanted.insert( tGatheredIds( tR )( tI ) );
            }
        }
        // An interface vertex can be an aura vertex with an empty T-matrix here.
        // Its owner supplies the full interpolation even if it has no local side set.
        for ( auto const & tNative : mVertices )
        {
            Vertex const * tVertex = &tNative;
            if ( !tWanted.count( tVertex->get_id() ) )
            {
                continue;
            }
            tAppend( tVertex->get_id() );
            tAppend( tVertex->get_owner() );
            auto tCoords = tVertex->get_coords();
            for ( uint tD = 0; tD < get_spatial_dim(); ++tD )
            {
                tAppend( tCoords( tD ) );
            }
            for ( uint tK = 0; tK < get_num_interpolations(); ++tK )
            {
                bool tHas   = mGlobalMeshIndexToLocalMeshIndex.count( tK ) && tVertex->get_interpolation( tK ) != nullptr;
                uint tCount = tHas ? tVertex->get_interpolation( tK )->get_ids().numel() : 0;
                tAppend( tCount );
                if ( !tCount )
                {
                    continue;
                }
                auto const * tInterp  = tVertex->get_interpolation( tK );
                auto         tIds     = tInterp->get_ids();
                auto         tOwners  = tInterp->get_owners();
                auto const & tWeights = *tInterp->get_weights();
                for ( uint tJ = 0; tJ < tCount; ++tJ )
                {
                    tAppend( tIds( tJ ) );
                    tAppend( tOwners( tJ ) );
                    tAppend( tWeights( tJ ) );
                }
            }
        }
        // Preserve the binary packet in unsigned-word storage supported by
        // MORIS communication. Track byte lengths so padding is never decoded.
        Matrix< DDSMat > tByteCounts;
        allgather_scalar< DDSMat >( static_cast< sint >( tLocal.size() ), tByteCounts );
        Matrix< DDUMat > tLocalData( ( tLocal.size() + sizeof( uint ) - 1 ) / sizeof( uint ), 1, 0 );
        if ( !tLocal.empty() )
        {
            std::memcpy( tLocalData.data(), tLocal.memptr(), tLocal.size() );
        }
        Vector< Matrix< DDUMat > > tGatheredData;
        gatherv_mats( tLocalData, tGatheredData );
        tGatheredData.resize( par_size() );
        Vector< char > tAll;
        for ( moris_index tR = 0; tR < par_size(); ++tR )
        {
            broadcast_mat( tGatheredData( tR ), 0 );
            if ( tByteCounts( tR ) > 0 )
            {
                auto const * tBytes = reinterpret_cast< char const * >( tGatheredData( tR ).data() );
                tAll.insert( tAll.size(), tBytes, tBytes + tByteCounts( tR ) );
            }
        }
        size_t tPos  = 0;
        auto   tRead = [ & ]( auto& aValue ) {
            MORIS_ERROR( tPos + sizeof( aValue ) <= tAll.size(), "Truncated contact vertex data" );
            std::memcpy( &aValue, tAll.memptr() + tPos, sizeof( aValue ) );
            tPos += sizeof( aValue );
        };
        moris::map< moris_id, std::unique_ptr< Contact_Ghost_Vertex > > tMerged;
        while ( tPos < tAll.size() )
        {
            auto tVertex = std::make_unique< Contact_Ghost_Vertex >();
            tRead( tVertex->mId );
            tRead( tVertex->mOwner );
            tVertex->mCoords.set_size( 1, get_spatial_dim() );
            for ( uint tD = 0; tD < get_spatial_dim(); ++tD )
            {
                tRead( tVertex->mCoords( tD ) );
            }
            moris_id tId     = tVertex->mId;
            auto&    tStored = tMerged[ tId ];
            if ( !tStored )
            {
                tStored = std::move( tVertex );
                while ( tStored->mInterpolations.size() < get_num_interpolations() )
                {
                    tStored->mInterpolations.emplace_back();
                }
            }
            for ( uint tK = 0; tK < get_num_interpolations(); ++tK )
            {
                uint tN = 0;
                tRead( tN );
                if ( !tN )
                {
                    continue;
                }
                auto tInterp = std::make_unique< Contact_Ghost_Interpolation >();
                tInterp->mIds.set_size( tN, 1 );
                tInterp->mOwners.set_size( tN, 1 );
                tInterp->mIndices.set_size( tN, 1 );
                Matrix< DDRMat > tWeights( tN, 1 );
                for ( uint tJ = 0; tJ < tN; ++tJ )
                {
                    tRead( tInterp->mIds( tJ ) );
                    tRead( tInterp->mOwners( tJ ) );
                    tRead( tWeights( tJ ) );
                    {
                        auto& tMap = mAdofMap( tK );
                        if ( !tMap.key_exists( tInterp->mIds( tJ ) ) )
                        {
                            moris_index tIndex          = tMap.size();
                            tMap[ tInterp->mIds( tJ ) ] = tIndex;
                        }
                        tInterp->mIndices( tJ ) = tMap.find( tInterp->mIds( tJ ) );
                    }
                }
                tInterp->set_weights( tWeights );
                // Prefer nonempty interpolation data; aura copies may be empty.
                if ( !tStored->mInterpolations( tK ) )
                {
                    tStored->mInterpolations( tK ) = std::move( tInterp );
                }
            }
        }
        for ( auto& tEntry : tMerged )
        {
            auto& tVertex   = tEntry.second;
            auto  tExisting = mVertexGlobalIdToLocalIndex.find( tVertex->mId );
            if ( tExisting != mVertexGlobalIdToLocalIndex.end() )
            {
                tVertex->mIndex                              = tExisting->second;
                mContactVertexOverrides[ tExisting->second ] = std::move( tVertex );
            }
            else
            {
                tVertex->mIndex                             = mVertices.size() + mContactVertices.size();
                mVertexGlobalIdToLocalIndex[ tVertex->mId ] = tVertex->mIndex;
                mContactVertices.emplace_back( std::move( tVertex ) );
            }
        }
        // Contact can introduce a neighbor beyond the original mesh aura. Use a
        // symmetric communicator table so MSI can request every imported basis.
        mCommunicationTable.set_size( 1, par_size() - 1 );
        uint tNeighbor = 0;
        for ( int tR = 0; tR < par_size(); ++tR )
        {
            if ( tR != par_rank() )
            {
                mCommunicationTable( tNeighbor++ ) = tR;
            }
        }
    }

    // uint Vertex_DataBase::mDim;
    //-----------------------------------------------------------------------------
    Interpolation_Mesh_DataBase_IP::Interpolation_Mesh_DataBase_IP( const Interpolation_Mesh& aBackgroundMesh )
            : mBackgroundMesh( aBackgroundMesh )
    {
    }

    //-----------------------------------------------------------------------------

    Interpolation_Mesh_DataBase_IP::~Interpolation_Mesh_DataBase_IP()
    {
    }

    //-----------------------------------------------------------------------------

    uint
    Interpolation_Mesh_DataBase_IP::get_spatial_dim() const
    {
        return mVertexCoordinates.n_rows();
    }

    //-----------------------------------------------------------------------------

    uint
    Interpolation_Mesh_DataBase_IP::get_num_entities(
            enum EntityRank   aEntityRank,
            const moris_index aIndex ) const
    {
        switch ( aEntityRank )
        {
            case EntityRank::NODE:
            {
                return mVertices.size() + mContactVertices.size();
                break;
            }
            case EntityRank::ELEMENT:
            {
                return mCells.size();
                break;
            }
            default:
            {
                MORIS_ERROR( 0, "Only support get num entities for nodes and elements currently" );
            }
                return 0;
        }
    }

    //-----------------------------------------------------------------------------

    MeshType
    Interpolation_Mesh_DataBase_IP::get_mesh_type() const
    {
        return MeshType::MTK;
    }

    // ----------------------------------------------------------------------------

    const Interpolation_Mesh& Interpolation_Mesh_DataBase_IP::get_background_mesh()
    {
        return mBackgroundMesh;
    }

    // ----------------------------------------------------------------------------

    Matrix< IndexMat >
    Interpolation_Mesh_DataBase_IP::get_entity_connected_to_entity_loc_inds(
            moris_index       aEntityIndex,
            enum EntityRank   aInputEntityRank,
            enum EntityRank   aOutputEntityRank,
            const moris_index aDiscretizationIndex ) const
    {
        MORIS_ERROR( 0, "get_entity_connected_to_entity_loc_inds not implemented for Interpolation_Mesh_DataBase_IP" );
        return { {} };
        // return mIPMesh.get_entity_connected_to_entity_loc_inds( aEntityIndex, aInputEntityRank, aOutputEntityRank, aDiscretizationIndex );
    }

    // ----------------------------------------------------------------------------

    Matrix< DDRMat >
    Interpolation_Mesh_DataBase_IP::get_node_coordinate( moris_index aNodeIndex ) const
    {
        if ( aNodeIndex >= (moris_index)mVertices.size() )
        {
            auto             tCoords = mContactVertices( aNodeIndex - mVertices.size() )->get_coords();
            Matrix< DDRMat > tColumn( get_spatial_dim(), 1 );
            for ( uint tD = 0; tD < get_spatial_dim(); ++tD )
            {
                tColumn( tD ) = tCoords( tD );
            }
            return tColumn;
        }
        return mVertexCoordinates.get_column( aNodeIndex );
    }

    // ----------------------------------------------------------------------------

    moris_id
    Interpolation_Mesh_DataBase_IP::get_glb_entity_id_from_entity_loc_index(
            moris_index aEntityIndex,
            EntityRank  aEntityRank,
            moris_index aDiscretizationIndex ) const
    {
        switch ( aEntityRank )
        {
            case ( EntityRank::NODE ):
                if ( aEntityIndex >= (moris_index)mVertices.size() )
                {
                    return mContactVertices( aEntityIndex - mVertices.size() )->get_id();
                }
                return mVertexIdList( aEntityIndex );
            case ( EntityRank::ELEMENT ):
                return mCellIdList( aEntityIndex );
            default:
                MORIS_ERROR( false, "Interpolation_Mesh_DataBase_IP::get_glb_entity_id_from_entity_loc_index() does not support given entity type" );
                return 0;
        }
    }

    // ----------------------------------------------------------------------------

    moris_index
    Interpolation_Mesh_DataBase_IP::get_loc_entity_ind_from_entity_glb_id(
            moris_id    aEntityId,
            EntityRank  aEntityRank,
            moris_index aDiscretizationIndex ) const
    {
        switch ( aEntityRank )
        {
            case ( EntityRank::NODE ):
            {
                auto tSearch = mVertexGlobalIdToLocalIndex.find( aEntityId );
                if ( tSearch not_eq mVertexGlobalIdToLocalIndex.end() )
                {
                    return tSearch->second;
                }
                else
                {
                    return -1;
                }
            }
            default:
                MORIS_ERROR( false, "Interpolation_Mesh_DataBase_IP::get_loc_entity_ind_from_entity_glb_id() does not support given entity type" );
                return -1;
        }
    }

    // ----------------------------------------------------------------------------

    uint
    Interpolation_Mesh_DataBase_IP::get_node_owner( moris_index aNodeIndex ) const
    {
        MORIS_ERROR( 0, "get_node_owner not implemented for Interpolation_Mesh_DataBase_IP" );
        return 0;
        // return mIPMesh.get_node_owner( aNodeIndex );
    }

    // ----------------------------------------------------------------------------

    Matrix< IdMat >
    Interpolation_Mesh_DataBase_IP::get_communication_table() const
    {
        return mCommunicationTable;
    }

    // ----------------------------------------------------------------------------

    Matrix< IndexMat >
    Interpolation_Mesh_DataBase_IP::get_element_indices_in_block_set( uint aSetIndex )
    {
        MORIS_ERROR( 0, "get_element_indices_in_block_set not implemented for Interpolation_Mesh_DataBase_IP" );
        return { {} };
        // return mIPMesh.get_element_indices_in_block_set( aSetIndex );
    }

    // ----------------------------------------------------------------------------

    enum CellTopology
    Interpolation_Mesh_DataBase_IP::get_blockset_topology( const std::string& aSetName )
    {
        MORIS_ERROR( 0, "get_blockset_topology not implemented for Interpolation_Mesh_DataBase_IP" );
        return CellTopology::UNDEFINED;
        // return mIPMesh.get_blockset_topology( aSetName );
    }

    // ----------------------------------------------------------------------------
    enum CellShape
    Interpolation_Mesh_DataBase_IP::get_IG_blockset_shape( const std::string& aSetName )
    {
        MORIS_ERROR( 0, "get_IG_blockset_shape not implemented for Interpolation_Mesh_DataBase_IP" );
        return CellShape::UNDEFINED;
        // return mIPMesh.get_IG_blockset_shape( aSetName );
    }

    // ----------------------------------------------------------------------------

    enum CellShape
    Interpolation_Mesh_DataBase_IP::get_IP_blockset_shape( const std::string& aSetName )
    {
        MORIS_ERROR( 0, "get_IP_blockset_shape not implemented for Interpolation_Mesh_DataBase_IP" );
        return CellShape::UNDEFINED;
        // return mIPMesh.get_IP_blockset_shape( aSetName );
    }

    // ----------------------------------------------------------------------------

    uint
    Interpolation_Mesh_DataBase_IP::get_element_owner( moris_index aElementIndex ) const
    {
        MORIS_ERROR( 0, "get_element_owner not implemented for Interpolation_Mesh_DataBase_IP" );
        return 0;
        // return mIPMesh.get_element_owner( aElementIndex );
    }

    // ----------------------------------------------------------------------------
    std::unordered_map< moris_id, moris_index >
    Interpolation_Mesh_DataBase_IP::get_vertex_glb_id_to_loc_vertex_ind_map() const
    {
        return mVertexGlobalIdToLocalIndex;
    }

    // ----------------------------------------------------------------------------
    Vertex&
    Interpolation_Mesh_DataBase_IP::get_mtk_vertex( moris_index aVertexIndex )
    {
        MORIS_ASSERT( aVertexIndex >= 0 && aVertexIndex < (moris_index)( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
        if ( mContactVertexOverrides.key_exists( aVertexIndex ) )
        {
            return *mContactVertexOverrides.find( aVertexIndex );
        }
        if ( aVertexIndex >= (moris_index)mVertices.size() )
        {
            return *mContactVertices( aVertexIndex - mVertices.size() );
        }
        return mVertices( aVertexIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vertex const &
    Interpolation_Mesh_DataBase_IP::get_mtk_vertex( moris_index aVertexIndex ) const
    {
        MORIS_ASSERT( aVertexIndex >= 0 && aVertexIndex < (moris_index)( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
        if ( mContactVertexOverrides.key_exists( aVertexIndex ) )
        {
            return *mContactVertexOverrides.find( aVertexIndex );
        }
        if ( aVertexIndex >= (moris_index)mVertices.size() )
        {
            return *mContactVertices( aVertexIndex - mVertices.size() );
        }
        return mVertices( aVertexIndex );
    }
    //--------------------------------------------------------------------------------------------------------------

    void
    Interpolation_Mesh_DataBase_IP::get_adof_map(
            const uint                    aBSplineIndex,
            map< moris_id, moris_index >& aAdofMap ) const
    {
        aAdofMap = mAdofMap( aBSplineIndex );
    }

    //--------------------------------------------------------------------------------------------------------------
    uint
    Interpolation_Mesh_DataBase_IP::get_num_interpolations()
    {
        return mMeshIndices.max() + 1;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Interpolation_Mesh_DataBase_IP::get_max_num_coeffs_on_proc( uint aDiscretizationIndex ) const
    {
        return mAdofMap( aDiscretizationIndex ).size();
    }

    //--------------------------------------------------------------------------------------------------------------

    mtk::Cell&
    Interpolation_Mesh_DataBase_IP::get_mtk_cell( moris_index aCellIndex )
    {
        MORIS_ASSERT( aCellIndex < (moris_index)mCells.size(), "index of the vertex specified exceeds the bounds" );
        return mCells( aCellIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    mtk::Cell const &
    Interpolation_Mesh_DataBase_IP::get_mtk_cell( moris_index aCellIndex ) const
    {
        MORIS_ASSERT( aCellIndex < (moris_index)mCells.size(), "index of the vertex specified exceeds the bounds" );
        return mCells( aCellIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_id
    Interpolation_Mesh_DataBase_IP::get_entity_id( enum EntityRank aEntityRank, moris_index aEntityIndex ) const
    {
        switch ( aEntityRank )
        {
            case EntityRank::NODE:
            {
                MORIS_ASSERT( aEntityIndex >= 0 && aEntityIndex < (moris_index)( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
                if ( aEntityIndex >= (moris_index)mVertices.size() )
                {
                    return mContactVertices( aEntityIndex - mVertices.size() )->get_id();
                }
                return mVertexIdList( aEntityIndex );
                break;
            }
            case EntityRank::ELEMENT:
            {
                MORIS_ASSERT( aEntityIndex < (moris_index)mCells.size(), "index of the vertex specified exceeds the bounds" );
                return mCellIdList( aEntityIndex );
                break;
            }
            default:
            {
                MORIS_ERROR( 0, "Only support get num entities for nodes and elements currently" );
            }
                return 0;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_id
    Interpolation_Mesh_DataBase_IP::get_entity_owner( enum EntityRank aEntityRank, moris_index aEntityIndex ) const
    {
        switch ( aEntityRank )
        {
            case EntityRank::NODE:
            {
                MORIS_ASSERT( aEntityIndex >= 0 && aEntityIndex < (moris_index)( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
                if ( aEntityIndex >= (moris_index)mVertices.size() )
                {
                    return mContactVertices( aEntityIndex - mVertices.size() )->get_owner();
                }
                return mVertexOwnerList( aEntityIndex );
                break;
            }
            case EntityRank::ELEMENT:
            {
                MORIS_ASSERT( aEntityIndex < (moris_index)mCells.size(), "index of the vertex specified exceeds the bounds" );
                return mCellOwnerList( aEntityIndex );
                break;
            }
            default:
            {
                MORIS_ERROR( 0, "Only support get num entities for nodes and elements currently" );
            }
                return 0;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    moris::real*
    Interpolation_Mesh_DataBase_IP::get_vertex_coords_ptr( moris_index aVertexIndex )
    {
        if ( aVertexIndex >= (moris_index)mVertices.size() )
        {
            return static_cast< Contact_Ghost_Vertex* >( mContactVertices( aVertexIndex - mVertices.size() ).get() )->mCoords.data();
        }
        moris::real* tCoordPointer = const_cast< real* >( mVertexCoordinates.colptr( aVertexIndex ) );

        return tCoordPointer;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vertex**
    Interpolation_Mesh_DataBase_IP::get_cell_vertices( moris_index aCellIndex )
    {
        return mCellToVertices.memptr() + mCellToVertexOffSet( aCellIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vertex_Interpolation**
    Interpolation_Mesh_DataBase_IP::get_vertex_interpolation( moris_index aVertexIndex )
    {
        return mVertexInterpoltionsPtrs.memptr() + mMeshIndices.numel() * aVertexIndex;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Interpolation_Mesh_DataBase_IP::get_local_mesh_index( const uint aBsplineMeshIndex )
    {
        std::unordered_map< moris_index, moris_index >::const_iterator tLoc =
                mGlobalMeshIndexToLocalMeshIndex.find( aBsplineMeshIndex );

        MORIS_ASSERT( tLoc != mGlobalMeshIndexToLocalMeshIndex.end(),
                "Interpolation_Mesh_DataBase_IP::get_local_mesh_index - Bspline mesh index not found: %d",
                aBsplineMeshIndex );

        return tLoc->second;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_id*
    Interpolation_Mesh_DataBase_IP::get_basis_ids( moris_index aVertexIndex, moris_index aOrder )
    {
        // moris_id* tBasisIdPointer = const_cast< moris_id* >( mBasisIds( aOrder ).memptr() + mOffSetTMatrix( aOrder )( aVertexIndex ) );
        moris_id* tBasisIdPointer = mBasisIds( aOrder ).memptr() + mOffSetTMatrix( aOrder )( aVertexIndex );
        return tBasisIdPointer;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_index*
    Interpolation_Mesh_DataBase_IP::get_basis_indicies( moris_index aVertexIndex, moris_index aOrder )
    {
        moris_id* tBasisIndPointer = mBasisIndices( aOrder ).memptr() + mOffSetTMatrix( aOrder )( aVertexIndex );
        return tBasisIndPointer;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris::real*
    Interpolation_Mesh_DataBase_IP::get_basis_weights( moris_index aVertexIndex, moris_index aOrder )
    {
        real* tBasisWeightsPointer = const_cast< real* >( mWeights( aOrder ).memptr() + mOffSetTMatrix( aOrder )( aVertexIndex ) );

        return tBasisWeightsPointer;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_id*
    Interpolation_Mesh_DataBase_IP::get_basis_owners( moris_index aVertexIndex, moris_index aOrder )
    {
        return mBasisOwners( aOrder ).memptr() + mOffSetTMatrix( aOrder )( aVertexIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_index
    Interpolation_Mesh_DataBase_IP::get_basis_length( moris_index aVertexIndex, moris_index aOrder )
    {
        return mOffSetTMatrix( aOrder )( aVertexIndex + 1 ) - mOffSetTMatrix( aOrder )( aVertexIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< mtk::Cell_Info >
    Interpolation_Mesh_DataBase_IP::get_cell_info_sp( moris_index aEntityIndex ) const
    {
        return mCellInfo;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris::Memory_Map
    Interpolation_Mesh_DataBase_IP::get_memory_usage()
    {
        moris::Memory_Map tMemoryMap;

        tMemoryMap.mMemoryMapData.reserve( 6 );

        // tMemoryMap.mMemoryMapData["misc"] = sizeof( mSpatilDim ) + sizeof( mIPDataBase ) + sizeof( mCellInfo );

        // tMemoryMap.mMemoryMapData["vertices"] = moris::internal_capacity( mVertices )
        //                                         + moris::internal_capacity( mVertexInterpolations )
        //                                         + mVertexInterpoltionsPtrs.capacity() * ( 1 + sizeof( void* ) );

        // tMemoryMap.mMemoryMapData["cells"] = mCellToVertices.capacity() * ( 1 + sizeof( moris_index ) )
        //                                      + moris::internal_capacity( mCells );

        // tMemoryMap.mMemoryMapData["id-owner-list"] = mVertexIdList.capacity() * ( 1 + sizeof( moris_id ) )
        //                                              + mCellIdList.capacity() * ( 1 + sizeof( moris_id ) )
        //                                              + mVertexOwnerList.capacity() * ( 1 + sizeof( moris_id ) )
        //                                              + mCellOwnerList.capacity() * ( 1 + sizeof( moris_id ) );

        // // Determine the map size for the
        // size_t tVertexGlbToLocalMapSize = 0;

        // uint  tBucketCount = mVertexGlobalIdToLocalIndex.bucket_count();
        // float tLoadFactor  = mVertexGlobalIdToLocalIndex.max_load_factor();
        // if ( tLoadFactor > 1.0 )
        // {
        //     tVertexGlbToLocalMapSize = (size_t)tBucketCount * tLoadFactor;
        // }
        // else
        // {
        //     tVertexGlbToLocalMapSize = (size_t)tBucketCount;
        // }

        // size_t tDofMapSize = 0;
        // for ( const auto& iMap : mAdofMap )
        // {
        //     tDofMapSize += ( sizeof( moris_id ) + sizeof( moris_id ) + sizeof( std::_Rb_tree_node_base ) ) * iMap.size();//+ sizeof(std::_Rb_tree);
        // }

        // tMemoryMap.mMemoryMapData["maps"] = tVertexGlbToLocalMapSize + +sizeof( mCommunicationTable ) + mCommunicationTable.capacity()
        //                                     + tDofMapSize;

        // // moris::Memory_Map tIPDataBaseMM;

        // // tIPDataBaseMM = mIPDataBase->get_memory_usage();

        // // tMemoryMap.mMemoryMapData["database"] = tIPDataBaseMM.sum();

        // tMemoryMap.par_print( "IP Mesh" );

        return tMemoryMap;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Interpolation_Mesh_DataBase_IP::free_memory()
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< IndexMat >
    Interpolation_Mesh_DataBase_IP::get_elements_connected_to_element_and_face_ind_loc_inds( moris_index aElementIndex ) const
    {
        MORIS_ERROR( 0, " get_elements_connected_to_element_and_face_ind_loc_inds not implemnted" );
        return { {} };
    }

}    // namespace moris::mtk
