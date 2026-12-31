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
#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Contact_Ghost_Vertex.hpp"
#include "cl_Tracer.hpp"
#include "fn_trans.hpp"

#include <set>
#include <type_traits>

namespace moris::mtk
{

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

    Vector< moris_index >
    Interpolation_Mesh_DataBase_IP::import_contact_vertices( Vector< moris_id > const & aVertexIds )
    {
        // send the same buffer to all ranks and collect the buffers of all ranks
        auto const tGatherAll = []( auto const & aBuffer ) {
            using Buffer = std::decay_t< decltype( aBuffer ) >;

            Vector< moris_index > tOtherRanks;
            for ( moris_index iRank = 0; iRank < par_size(); ++iRank )
            {
                if ( iRank != par_rank() )
                {
                    tOtherRanks.push_back( iRank );
                }
            }

            Vector< Buffer > tReceived;
            if ( par_size() > 1 )
            {
                communicate_vectors( tOtherRanks, Vector< Buffer >( tOtherRanks.size(), aBuffer ), tReceived );
            }
            tReceived.push_back( aBuffer );
            return tReceived;
        };

        // ids of the requested vertices of all ranks
        std::set< moris_id > tRequestedIds;
        for ( Vector< moris_id > const & tIds : tGatherAll( aVertexIds ) )
        {
            tRequestedIds.insert( tIds.begin(), tIds.end() );
        }

        // Number of basis functions of a local vertex. A vertex in the aura may have no interpolation on this rank.
        auto const tGetNumBasis = [ this ]( Vertex const & aVertex, uint aMeshIndex ) -> uint {
            if ( mGlobalMeshIndexToLocalMeshIndex.count( aMeshIndex ) == 0 || aVertex.get_interpolation( aMeshIndex ) == nullptr )
            {
                return 0;
            }
            return aVertex.get_interpolation( aMeshIndex )->get_ids().numel();
        };

        if ( par_size() > 1 )
        {
            const uint tDim               = this->get_spatial_dim();
            const uint tNumInterpolations = this->get_num_interpolations();

            // Pack every requested vertex known on this rank. Ids are exactly representable as reals.
            Vector< real > tBuffer;
            for ( Vertex const & tVertex : mVertices )
            {
                if ( tRequestedIds.count( tVertex.get_id() ) == 0 )
                {
                    continue;
                }

                tBuffer.push_back( tVertex.get_id() );
                tBuffer.push_back( tVertex.get_owner() );
                const Matrix< DDRMat > tCoords = tVertex.get_coords();
                for ( uint iDim = 0; iDim < tDim; ++iDim )
                {
                    tBuffer.push_back( tCoords( iDim ) );
                }

                for ( uint iMesh = 0; iMesh < tNumInterpolations; ++iMesh )
                {
                    const uint tNumBasis = tGetNumBasis( tVertex, iMesh );
                    tBuffer.push_back( tNumBasis );
                    if ( tNumBasis == 0 )
                    {
                        continue;
                    }

                    Vertex_Interpolation const * tInterpolation = tVertex.get_interpolation( iMesh );
                    const Matrix< IdMat >        tIds           = tInterpolation->get_ids();
                    const Matrix< IdMat >        tOwners        = tInterpolation->get_owners();
                    const Matrix< DDRMat >&      tWeights       = *tInterpolation->get_weights();
                    for ( uint iBasis = 0; iBasis < tNumBasis; ++iBasis )
                    {
                        tBuffer.push_back( tIds( iBasis ) );
                        tBuffer.push_back( tOwners( iBasis ) );
                        tBuffer.push_back( tWeights( iBasis ) );
                    }
                }
            }

            // Merge the copies of all ranks; for each discretization, one copy with an interpolation is sufficient.
            std::map< moris_id, std::unique_ptr< Contact_Ghost_Vertex > > tImported;
            for ( Vector< real > const & tData : tGatherAll( tBuffer ) )
            {
                size_t tPosition = 0;
                while ( tPosition < tData.size() )
                {
                    const moris_id tId = tData( tPosition++ );

                    std::unique_ptr< Contact_Ghost_Vertex >& tVertex = tImported[ tId ];
                    if ( tVertex == nullptr )
                    {
                        tVertex      = std::make_unique< Contact_Ghost_Vertex >();
                        tVertex->mId = tId;
                        tVertex->mCoords.set_size( 1, tDim );
                        for ( uint iMesh = 0; iMesh < tNumInterpolations; ++iMesh )
                        {
                            tVertex->mInterpolations.emplace_back();
                        }
                    }

                    tVertex->mOwner = tData( tPosition++ );
                    for ( uint iDim = 0; iDim < tDim; ++iDim )
                    {
                        tVertex->mCoords( iDim ) = tData( tPosition++ );
                    }

                    for ( uint iMesh = 0; iMesh < tNumInterpolations; ++iMesh )
                    {
                        const uint tNumBasis = tData( tPosition++ );
                        if ( tNumBasis == 0 || tVertex->mInterpolations( iMesh ) != nullptr )
                        {
                            tPosition += 3 * tNumBasis;
                            continue;
                        }

                        auto             tInterpolation = std::make_unique< Contact_Ghost_Interpolation >();
                        Matrix< DDRMat > tWeights( tNumBasis, 1 );
                        tInterpolation->mIds.set_size( tNumBasis, 1 );
                        tInterpolation->mOwners.set_size( tNumBasis, 1 );
                        for ( uint iBasis = 0; iBasis < tNumBasis; ++iBasis )
                        {
                            tInterpolation->mIds( iBasis )    = tData( tPosition++ );
                            tInterpolation->mOwners( iBasis ) = tData( tPosition++ );
                            tWeights( iBasis )                = tData( tPosition++ );
                        }
                        tInterpolation->set_weights( tWeights );
                        tVertex->mInterpolations( iMesh ) = std::move( tInterpolation );
                    }
                }
            }

            // Add the vertices that are missing on this rank or have no interpolation here.
            for ( auto& [ tId, tVertex ] : tImported )
            {
                auto const tExisting = mVertexGlobalIdToLocalIndex.find( tId );
                if ( tExisting != mVertexGlobalIdToLocalIndex.end() )
                {
                    // vertices of an earlier import are complete
                    const moris_index tIndex = tExisting->second;
                    if ( tIndex >= static_cast< moris_index >( mVertices.size() ) || mContactVertexOverrides.count( tIndex ) > 0 )
                    {
                        continue;
                    }

                    bool tIsComplete = true;
                    for ( uint iMesh = 0; iMesh < tNumInterpolations; ++iMesh )
                    {
                        tIsComplete = tIsComplete && ( tVertex->mInterpolations( iMesh ) == nullptr || tGetNumBasis( mVertices( tIndex ), iMesh ) > 0 );
                    }
                    if ( tIsComplete )
                    {
                        continue;
                    }
                    tVertex->mIndex = tIndex;
                }
                else
                {
                    tVertex->mIndex = this->get_num_nodes();
                }

                // number the basis functions that are new on this rank
                for ( uint iMesh = 0; iMesh < tNumInterpolations; ++iMesh )
                {
                    if ( tVertex->mInterpolations( iMesh ) == nullptr )
                    {
                        continue;
                    }

                    Contact_Ghost_Interpolation& tInterpolation = *tVertex->mInterpolations( iMesh );
                    tInterpolation.mIndices.set_size( tInterpolation.mIds.numel(), 1 );
                    for ( uint iBasis = 0; iBasis < tInterpolation.mIds.numel(); ++iBasis )
                    {
                        const moris_id tBasisId = tInterpolation.mIds( iBasis );
                        if ( !mAdofMap( iMesh ).key_exists( tBasisId ) )
                        {
                            const moris_index tBasisIndex = mAdofMap( iMesh ).size();
                            mAdofMap( iMesh )[ tBasisId ] = tBasisIndex;
                        }
                        tInterpolation.mIndices( iBasis ) = mAdofMap( iMesh ).find( tBasisId );
                    }
                }

                // the mesh takes over the vertex
                const moris_index tIndex = tVertex->mIndex;
                if ( tIndex < static_cast< moris_index >( mVertices.size() ) )
                {
                    mContactVertexOverrides[ tIndex ] = std::move( tVertex );
                }
                else
                {
                    mVertexGlobalIdToLocalIndex[ tId ] = tIndex;
                    mContactVertices.emplace_back( std::move( tVertex ) );
                }
            }

            // contact can connect any two ranks
            mCommunicationTable.set_size( par_size() - 1, 1 );
            uint tNeighbor = 0;
            for ( moris_index iRank = 0; iRank < par_size(); ++iRank )
            {
                if ( iRank != par_rank() )
                {
                    mCommunicationTable( tNeighbor++ ) = iRank;
                }
            }
        }

        // indices of the requested vertices on this rank
        Vector< moris_index > tIndices;
        tIndices.reserve( tRequestedIds.size() );
        for ( const moris_id tId : tRequestedIds )
        {
            auto const tEntry = mVertexGlobalIdToLocalIndex.find( tId );
            MORIS_ERROR( tEntry != mVertexGlobalIdToLocalIndex.end(),
                    "Interpolation_Mesh_DataBase_IP::import_contact_vertices - vertex %d does not exist on any rank.",
                    tId );
            tIndices.push_back( tEntry->second );
        }
        return tIndices;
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
        if ( aNodeIndex >= static_cast< moris_index >( mVertices.size() ) )
        {
            return trans( mContactVertices( aNodeIndex - mVertices.size() )->get_coords() );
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
                return this->get_entity_id( EntityRank::NODE, aEntityIndex );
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
        MORIS_ASSERT( aVertexIndex < static_cast< moris_index >( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
        if ( aVertexIndex >= static_cast< moris_index >( mVertices.size() ) )
        {
            return *mContactVertices( aVertexIndex - mVertices.size() );
        }

        // vertices without an interpolation on this rank are replaced by an imported copy
        auto const tOverride = mContactVertexOverrides.find( aVertexIndex );
        if ( tOverride != mContactVertexOverrides.end() )
        {
            return *tOverride->second;
        }
        return mVertices( aVertexIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vertex const &
    Interpolation_Mesh_DataBase_IP::get_mtk_vertex( moris_index aVertexIndex ) const
    {
        MORIS_ASSERT( aVertexIndex < static_cast< moris_index >( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
        if ( aVertexIndex >= static_cast< moris_index >( mVertices.size() ) )
        {
            return *mContactVertices( aVertexIndex - mVertices.size() );
        }

        // vertices without an interpolation on this rank are replaced by an imported copy
        auto const tOverride = mContactVertexOverrides.find( aVertexIndex );
        if ( tOverride != mContactVertexOverrides.end() )
        {
            return *tOverride->second;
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
                MORIS_ASSERT( aEntityIndex < static_cast< moris_index >( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
                if ( aEntityIndex >= static_cast< moris_index >( mVertices.size() ) )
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
                MORIS_ASSERT( aEntityIndex < static_cast< moris_index >( mVertices.size() + mContactVertices.size() ), "index of the vertex specified exceeds the bounds" );
                if ( aEntityIndex >= static_cast< moris_index >( mVertices.size() ) )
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
