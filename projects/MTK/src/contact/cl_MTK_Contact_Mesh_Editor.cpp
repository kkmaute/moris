/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_Contact_Mesh_Editor.cpp
 *
 */

#include "cl_MTK_Contact_Mesh_Editor.hpp"
#include "cl_MTK_Set_Communicator.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_MTK_MappingResult.hpp"
#include "cl_MTK_PointPairs.hpp"
#include "cl_MTK_Nonconformal_Side_Cluster.hpp"
#include "cl_MTK_Nonconformal_Side_Set.hpp"
#include "cl_MTK_Cell.hpp"
#include "cl_Matrix_Arma_Dynamic.hpp"
#include "cl_Vector.hpp"
#include "fn_assert.hpp"
#include "fn_join_horiz.hpp"
#include "cl_MTK_Enums.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"
#include "cl_Tracer.hpp"
#include <algorithm>
#include <iterator>
#include <set>
#include <string>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <tuple>
#include <map>
#include "fn_MTK_Param_Assert.hpp"

namespace moris::mtk
{
    std::unordered_map< moris_index, std::map< std::pair< moris_index, moris_index >, Contact_Mesh_Editor::ResultIndices > >
    Contact_Mesh_Editor::extract_cluster_pairing( MappingResult const &aMappingResult ) const
    {
        // Map from every cluster on the leader side to every cluster on which a mapping was successful on the follower side.
        // The second map stores all indices in the aMappingResult that belong to this cluster pair.
        // This stage does not yet group the indices by the cell pairs.
        // Unmapped clusters are represented by empty maps. They do not create
        // contact elements; their DOF dependencies are registered separately.
        uint const tNumClusters = mSideSets( aMappingResult.mSourceMeshIndex )->get_num_clusters_on_set();

        std::unordered_map< moris_index, std::map< std::pair< moris_index, moris_index >, Vector< moris_index > > > tClusterPairs( tNumClusters );
        for ( moris_index i = 0; i < static_cast< moris_index >( aMappingResult.mSourceClusterIndex.size() ); ++i )
        {
            moris_index const &tSourceClusterIndex = aMappingResult.mSourceClusterIndex( i );
            if ( aMappingResult.mTargetClusterIndex( i ) == -1 )    // the mapping on this cluster (in this result index) was not successful
            {
                if ( tClusterPairs.find( tSourceClusterIndex ) == tClusterPairs.end() )    // the cluster has not been mapped yet (prevents overwriting of the map)
                {
                    tClusterPairs[ tSourceClusterIndex ] = {};    // empty map for clusters that have not been mapped
                }
            }
            else
            {
                moris_index const &tTargetClusterIndex = aMappingResult.mTargetClusterIndex( i );
                moris_index const &tTargetSideSetIndex = aMappingResult.mTargetSideSetIndices( i );

                // to locate the correct cluster pair, we need to provide the cluster index as well as the side set on which the cluster is located
                std::pair< moris_index, moris_index > const tTargetLocator = std::make_pair( tTargetClusterIndex, tTargetSideSetIndex );
                tClusterPairs[ tSourceClusterIndex ][ tTargetLocator ].push_back( i );
            }
        }
        return tClusterPairs;
    }

    std::map< Contact_Mesh_Editor::CellPair, Contact_Mesh_Editor::ResultIndices >
    Contact_Mesh_Editor::extract_cell_pairing( MappingResult const &aMappingResult, const Vector< moris_index > &aResultIndices )
    {
        std::map< Contact_Mesh_Editor::CellPair, Contact_Mesh_Editor::ResultIndices > tCellPairs;
        for ( moris_index const &tResultIndex : aResultIndices )
        {
            const moris_index &tSourceCellIndex = aMappingResult.mSourceCellIndex( tResultIndex );
            const moris_index &tTargetCellIndex = aMappingResult.mTargetCellIndices( tResultIndex );

            const std::pair< moris_index, moris_index > tCellPair = std::make_pair( tSourceCellIndex, tTargetCellIndex );

            tCellPairs[ tCellPair ].push_back( tResultIndex );
        }
        return tCellPairs;
    }

    std::map< Contact_Mesh_Editor::SetPair, Vector< Nonconformal_Side_Cluster > >
    Contact_Mesh_Editor::convert_mapping_result_to_nonconformal_side_clusters( MappingResult const &aMappingResult ) const
    {
        moris_index const tSourceMeshIndex = aMappingResult.mSourceMeshIndex;

        // extract the cluster pairs and the corresponding cell pairs from the mapping result this will act as a basis to create the nonconformal side clusters
        std::unordered_map< moris_index, std::map< std::pair< moris_index, moris_index >, Contact_Mesh_Editor::ResultIndices > > tClusterPairs = extract_cluster_pairing( aMappingResult );
        // Since we know the number of unique cluster-pairs, we can reserve the correct amount of memory for the nonconformal side clusters
        std::map< SetPair, Vector< Nonconformal_Side_Cluster > > tNonconformalSideClusters;

        // loop over every cluster of the source side and create a nonconformal side cluster for each mapped target cluster
        for ( const auto &[ tSourceClusterIndex, tTargetClusterToResultMap ] : tClusterPairs )
        {
            // Only mapped cell pairs create nonconformal contact clusters.
            if ( tTargetClusterToResultMap.empty() )
            {
                continue;
            }
            for ( const auto &[ tTargetClusterLocator, tResultIndices ] : tTargetClusterToResultMap )
            {
                Vector< IntegrationPointPairs > tIntegrationPointPairs;    // bundles of integration points that were mapped from the leader side to the follower side cells
                // for this cluster-cluster pairing, get the pairing of their cells (using the indices, the access to the corresponding indices
                // in the mapping result is guaranteed to be correct)
                std::map< Contact_Mesh_Editor::CellPair, Contact_Mesh_Editor::ResultIndices > tCellPairing = extract_cell_pairing( aMappingResult, tResultIndices );
                for ( auto const &[ tCellPair, tCellResults ] : tCellPairing )
                {
                    populate_integration_point_pairs( aMappingResult, tIntegrationPointPairs, tCellResults );
                }
                auto const &[ tTargetClusterIndex, tTargetMeshIndex ] = tTargetClusterLocator;
                SetPair const  tSetPair                               = std::make_pair( tSourceMeshIndex, tTargetMeshIndex );
                Cluster const *tLeaderCluster                         = mSideSets( tSourceMeshIndex )->get_clusters_by_index( tSourceClusterIndex );
                Cluster const *tFollowerCluster                       = nullptr;
#ifdef MORIS_HAVE_ARBORX
                tFollowerCluster = mPointMapper.get_cluster( tTargetMeshIndex, tTargetClusterIndex );
#else
                tFollowerCluster = mSideSets( tTargetMeshIndex )->get_clusters_by_index( tTargetClusterIndex );
#endif

                mDofRegistrationClusters[ tSetPair ].push_back( tLeaderCluster );
                mDofRegistrationClusters[ tSetPair ].push_back( tFollowerCluster );

                // append a new nonconformal side cluster
                tNonconformalSideClusters[ tSetPair ].emplace_back(
                        tLeaderCluster,
                        tFollowerCluster,
                        tIntegrationPointPairs );
            }
        }
        return tNonconformalSideClusters;
    }
    void Contact_Mesh_Editor::populate_integration_point_pairs(
            MappingResult const                      &aMappingResult,
            Vector< IntegrationPointPairs >          &aIntegrationPointPairs,
            Contact_Mesh_Editor::ResultIndices const &aCellResults ) const
    {
        // Create integration-point pairs for this cell pair.
        Vector< moris_index > tIntegrationPointResultColumns;
        for ( uint iResult = 0; iResult < aCellResults.size(); iResult++ )
        {
            size_t const tMappingResultColumn = aCellResults( iResult );
            if ( is_integration_point_result_index( tMappingResultColumn ) )
            {
                tIntegrationPointResultColumns.push_back( tMappingResultColumn );
            }
        }

        if ( tIntegrationPointResultColumns.size() > 0 )
        {
            aIntegrationPointPairs.push_back( create_integration_point_pairs_from_results( tIntegrationPointResultColumns, aMappingResult ) );
        }
    }

    IntegrationPointPairs Contact_Mesh_Editor::create_integration_point_pairs_from_results(
            Vector< moris_index > const &aResultIndices,
            MappingResult const         &aMappingResult ) const
    {
        size_t const tNumResults = aResultIndices.size();

        Matrix< DDRMat > tQWeights = mIntegrator.get_weights();
        Matrix< DDRMat > tQPoints  = mIntegrator.get_points();

        // the leader and follower cell indices are the same for each result in this method!
        moris_index const tLeaderCellIndex   = aMappingResult.mSourceCellIndex( aResultIndices( 0 ) );
        moris_index const tFollowerCellIndex = aMappingResult.mTargetCellIndices( aResultIndices( 0 ) );
        Vector< real >    tWeights( tNumResults );
        Vector< real >    tDistances( tNumResults );
        Matrix< DDRMat >  tNormals( aMappingResult.mNormals.n_rows(), tNumResults );
        Matrix< DDRMat >  tReferenceNormals( aMappingResult.mReferenceNormals.n_rows(), tNumResults );
        Matrix< DDRMat >  tLeaderParametricCoords( tQPoints.n_rows(), tNumResults );
        Matrix< DDRMat >  tFollowerParametricCoords( tQPoints.n_rows(), tNumResults, -1.0 );

        // loop over each index in the mapping result for this pair of cells
        for ( uint iIndex = 0; iIndex < tNumResults; ++iIndex )
        {
            /* To get the correct column in the mapping result, we have to index into the list of result columns.
             * E.g. for a cell-cell pair, the mapping result columns are [ 3, 6, 8, 9 ] which means that the
             * mapping results of the first integration point (that got mapped successfully on the other cell) is stored in column 3, the second in column 6 and so on. */
            size_t const tMappingResultColumn = aResultIndices( iIndex );

            /* Depending on the index in the mapping result, the correct column in the list of integration points (tQPoints) has to be determined.
             * Since the integration points are repeated for each cell, the index is the remainder of the division by the number of integration points.
             * E.g we have 4 integration points per cell and 3 cells. The results in the mapping will refer to the integration points in columns
             * [ 0, 1, 2, 3, 0, 1, 2, 3, 0, 1 ,2 ,3 ] and so on. */
            size_t const tIntegrationPointIndex = get_integration_point_index( tMappingResultColumn );
            tWeights( iIndex )                  = tQWeights( tIntegrationPointIndex );
            tDistances( iIndex )                = aMappingResult.mSignedDistance( tMappingResultColumn );
            tLeaderParametricCoords.set_column( iIndex, tQPoints.get_column( tIntegrationPointIndex ) );
            MORIS_ASSERT(
                    tLeaderCellIndex == aMappingResult.mSourceCellIndex( tMappingResultColumn ),
                    "Leader cell index does not match! This means that the pre-filtering of result indices did not work correctly!" );
            MORIS_ASSERT(
                    tFollowerCellIndex == aMappingResult.mTargetCellIndices( tMappingResultColumn ),
                    "Follower cell index does not match! This means that the pre-filtering of result indices did not work correctly!" );

            // Fill spatial coordinates from mapping result (already validated in populate_integration_point_pairs).
            auto tCoordinate = aMappingResult.mTargetParametricCoordinate.get_column( tMappingResultColumn );

            if ( tCoordinate.n_rows == 2 )
            {
                assert_param_in_bounds_box( tCoordinate, "Contact_Mesh_Editor::create_integration_point_pairs (box)" );
            }
            else if ( tCoordinate.n_rows == 3 )
            {
                assert_param_in_bounds_simplex( tCoordinate, "Contact_Mesh_Editor::create_integration_point_pairs (simplex)" );
            }


            for ( uint iCoord = 0; iCoord < tCoordinate.n_rows; ++iCoord )
            {
                tFollowerParametricCoords( iCoord, iIndex ) = tCoordinate( iCoord );
            }
            tNormals.set_column( iIndex, aMappingResult.mNormals.get_column( tMappingResultColumn ) );
            tReferenceNormals.set_column( iIndex, aMappingResult.mReferenceNormals.get_column( tMappingResultColumn ) );
        }

        return {
            tLeaderCellIndex,
            tLeaderParametricCoords,
            tFollowerCellIndex,
            tFollowerParametricCoords,
            tWeights,
            tDistances,
            tNormals,
            tReferenceNormals
        };
    }

    Vector< MappingResult > Contact_Mesh_Editor::perform_mapping( const Matrix< DDRMat > &aPointsToMap ) const
    {
        Tracer tTracer( "Contact Mesh Editor", "Update", "Perform Mapping" );
        // Ensure mapping points are integration (quadrature) points only
        MORIS_ASSERT( aPointsToMap.n_cols() == mIntegrator.get_points().n_cols(),
                "Contact_Mesh_Editor::perform_mapping - aPointsToMap must contain integration points only (n_integration_points)" );
        // get all possible source side sets that have been specified in the candidate pairings
        std::set< moris_index > tSourceSideSets;
        std::transform(
                mCandidatePairs.begin(),
                mCandidatePairs.end(),
                std::inserter( tSourceSideSets, tSourceSideSets.end() ),
                []( auto const &aPair ) { return aPair.first; } );

        Vector< MappingResult > tMappingResults;
        tMappingResults.reserve( tSourceSideSets.size() );

        for ( moris_index const &tSourceSideSet : tSourceSideSets )
        {
            MappingResult tResult = mPointMapper.map( tSourceSideSet, aPointsToMap, mMaxNegativeRayLength, mMaxPositiveRayLength );
            tMappingResults.push_back( tResult );
        }

#ifdef MORIS_HAVE_ARBORX
        uint tRemotePoints = 0;
        for ( auto const &tResult : tMappingResults )
        {
            for ( uint tI = 0; tI < tResult.mTargetClusterIndex.size(); ++tI )
            {
                auto tTargetSet = tResult.mTargetSideSetIndices( tI );
                if ( tResult.mTargetClusterIndex( tI ) >= 0 && tTargetSet >= 0
                        && tResult.mTargetClusterIndex( tI ) >= (moris_index)mSideSets( tTargetSet )->get_num_clusters_on_set() )
                {
                    ++tRemotePoints;
                }
            }
        }
        MORIS_LOG_SPEC( "Remote mapped contact points", sum_all( tRemotePoints ) );
#endif
        return tMappingResults;
    }

    void Contact_Mesh_Editor::update_nonconformal_side_sets() const
    {
        Tracer tTracer( "Contact Mesh Editor", "Update", "Updating Nonconformal Side Sets" );
        // removes all nonconformal sidesets and clusters from the IGMesh
        mIGMesh->reset_nonconformal_side_set();
        mDofRegistrationClusters.clear();

        // each MappingResult will contain the mapping results for one source (leader) side set to many target (follower) side sets
        Vector< MappingResult > const tMappingResults = perform_mapping( get_points_to_map() );

        // we convert each mapping result to a list of nonconformal side clusters, grouped by the source- and target side sets
        std::map< SetPair, Vector< Nonconformal_Side_Cluster > > tConvertedResults;
        for ( const MappingResult &tMappingResult : tMappingResults )
        {
            tConvertedResults.merge( convert_mapping_result_to_nonconformal_side_clusters( tMappingResult ) );
        }

        // Every candidate name must exist in the same order on every rank,
        // including ranks with no mapped integration points on that interface.
        for ( auto const &tPair : mCandidatePairs )
        {
            tConvertedResults[ tPair ];
        }

        // get the total number of nonconformal side clusters to reserve the correct amount of memory
        size_t const tNumNonconformalSideClusters = std::accumulate(
                tConvertedResults.begin(),
                tConvertedResults.end(),
                0,
                []( size_t aSum, auto const &aPair ) { return aSum + aPair.second.size(); } );

        // std::cout << "Number of nonconformal side clusters: " << tNumNonconformalSideClusters << std::endl;

        // every possible nonconformal set has to be (at least) created (even if it does not contain any clusters)
        // We therefore take all candidate pairs and remove the ones that will be created based on the mapping.
        // the remaining set pairs will be used to create empty nonconformal side sets.
        std::set< SetPair > tAllPossibleSetPairs;
        for ( const std::pair< moris_index, moris_index > &tPair : mCandidatePairs )
        {
            tAllPossibleSetPairs.insert( tPair );
        }

        // the number of nonconformal side clusters that get stored in the IGMesh has to be reserved beforehand.
        // If a reallocation of memory would be necessary, the pointers to the nonconformal side clusters would be invalidated, which would
        // lead to wrong references being stored in the nonconformal side sets.
        mIGMesh->reserve_nonconformal_side_clusters( tNumNonconformalSideClusters );
        // each group of unique source- and target side set-pairs will be stored in a nonconformal side set
        for ( auto const &[ tSetPair, tNonconformalSideClusters ] : tConvertedResults )
        {
            tAllPossibleSetPairs.erase( tSetPair );
            mIGMesh->add_nonconformal_side_set(
                    this->get_nonconformal_side_set_name( tSetPair ),
                    tNonconformalSideClusters,
                    mSideSets( tSetPair.first )->get_set_colors()    // TODO: Is this correct? Just using the color of the first set...
            );
        }

        // create empty nonconformal side sets for the remaining candidate pairs
        for ( const SetPair &tSetPair : tAllPossibleSetPairs )
        {
            mIGMesh->add_nonconformal_side_set(
                    this->get_nonconformal_side_set_name( tSetPair ),
                    Vector< Nonconformal_Side_Cluster >{},
                    mSideSets( tSetPair.first )->get_set_colors()    // TODO: Is this correct? Just using the color of the first set...
            );
        }
        Vector< Set * > tSets;
        for ( auto const &tPair : tConvertedResults )
        {
            auto *tSet = dynamic_cast< Nonconformal_Side_Set * >(
                    mIGMesh->get_set_by_name( get_nonconformal_side_set_name( tPair.first ) ) );
            tSet->set_interpolation_info_from_source( *mSideSets( tPair.first.first ) );
            tSets.push_back( tSet );
        }
        Set_Communicator tSetCommunicator( tSets );
    }

    std::string Contact_Mesh_Editor::get_nonconformal_side_set_name( Contact_Mesh_Editor::SetPair const &tSetPair ) const
    {
        // as the bulk phase information is not available at this point of the code,
        // we have to use the side set names instead to extract the correct bulk phase information.
        std::string const &tSourceMeshName = mSideSets( tSetPair.first )->get_set_name();
        std::string const &tTargetMeshName = mSideSets( tSetPair.second )->get_set_name();

        auto const &[ tSourceB0, tSourceB1 ] = get_leaderphase_from_set_name( tSourceMeshName );
        auto const &[ tTargetB0, tTargetB1 ] = get_leaderphase_from_set_name( tTargetMeshName );

        return "ncss|iside_b0_" + tSourceB0 + "_b1_" + tSourceB1 + "|iside_b0_" + tTargetB0 + "_b1_" + tTargetB1;
    }

    std::pair< std::string, std::string > Contact_Mesh_Editor::get_leaderphase_from_set_name( std::string const &aSideSetName )
    {
        // the format of the side set names is "iside_b0_<leader_phase>_b1_<follower_phase>"
        size_t const       tB0Pos   = aSideSetName.find( "_b0_" );
        size_t const       tB1Pos   = aSideSetName.find( "_b1_" );
        std::string const &tB0Phase = aSideSetName.substr( tB0Pos + 4, tB1Pos - tB0Pos - 4 );
        std::string const &tB1Phase = aSideSetName.substr( tB1Pos + 4 );
        return { tB0Phase, tB1Phase };
    }

    void Contact_Mesh_Editor::update_ip_element_displacements( std::vector< std::tuple< moris_index, Matrix< DDRMat > > > const &aIPElementDisplacements )
    {
        // Forward IP element displacement updates to the mapper.
        this->mPointMapper.update_ip_element_displacements( aIPElementDisplacements );
    }

    Vector< Side_Set const * > Contact_Mesh_Editor::get_side_sets() const
    {
        return mSideSets;
    }

    Vector< Vertex const * >
    Contact_Mesh_Editor::get_dof_registration_vertices( std::string const &aSetName ) const
    {
        std::map< moris_index, Vertex const * > tUniqueVertices;
        for ( auto const &tEntry : mDofRegistrationClusters )
        {
            if ( get_nonconformal_side_set_name( tEntry.first ) != aSetName )
            {
                continue;
            }
            for ( auto const *tCluster : tEntry.second )
            {
                for ( auto const *tVertex : tCluster->get_interpolation_cell().get_vertex_pointers() )
                {
                    tUniqueVertices.emplace( tVertex->get_index(), tVertex );
                }
            }
        }
        Vector< Vertex const * > tVertices;
        tVertices.reserve( tUniqueVertices.size() );
        for ( auto const &tEntry : tUniqueVertices )
        {
            tVertices.push_back( tEntry.second );
        }
        return tVertices;
    }

    void Contact_Mesh_Editor::append_remote_contact_vertices( Vector< Vertex const * > &aVertices ) const
    {
#ifdef MORIS_HAVE_ARBORX
        for ( auto const &tPair : mCandidatePairs )
        {
            for ( moris_index const tMesh : { tPair.first, tPair.second } )
            {
                for ( auto const *tRemote : mPointMapper.get_remote_clusters( tMesh ) )
                {
                    auto const &tCell = tRemote->get_interpolation_cell();
                    for ( auto const *tVertex : tCell.get_vertex_pointers() )
                    {
                        aVertices.push_back( tVertex );
                    }
                }
            }
        }
#endif
    }

    Matrix< DDRMat > Contact_Mesh_Editor::get_points_to_map() const
    {
        Matrix< DDRMat > const tAllPoints      = mIntegrator.get_points();
        uint const             tNumSpatialRows = tAllPoints.n_rows() - 1;    // last row is time
        return tAllPoints( { 0, tNumSpatialRows - 1 }, { 0, tAllPoints.n_cols() - 1 } );
    }

    bool Contact_Mesh_Editor::is_integration_point_result_index( moris_index aMappingResultColumnIndex ) const
    {
        size_t const tNumMappedPoints   = get_points_to_map().n_cols();
        size_t const nIntegrationPoints = mIntegrator.get_number_of_points();
        MORIS_ASSERT( tNumMappedPoints >= nIntegrationPoints, "Contact_Mesh_Editor::is_integration_point_result_index - inconsistent mapping sizes." );
        size_t const nNodalPoints = tNumMappedPoints - nIntegrationPoints;
        size_t const nLocalIndex  = aMappingResultColumnIndex % tNumMappedPoints;
        return nLocalIndex >= nNodalPoints;
    }

    moris_index Contact_Mesh_Editor::get_integration_point_index( moris_index aMappingResultColumnIndex ) const
    {
        size_t const tNumMappedPoints = get_points_to_map().n_cols();
        MORIS_ASSERT( tNumMappedPoints > 0, "Contact_Mesh_Editor::get_integration_point_index - no points to map." );
        return aMappingResultColumnIndex % tNumMappedPoints;
    }

    // Nodal point handling - currently unused, commented out
    // moris_index Contact_Mesh_Editor::get_node_coordinate_index( moris_index aMappingResultColumnIndex ) const
    // {
    //     //size_t const nNodalPoints = get_nodal_parametric_coordinates().n_cols();
    //     return aMappingResultColumnIndex % ( mIntegrator.get_number_of_points() );
    // }

}    // namespace moris::mtk
