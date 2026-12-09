/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_QuadraturePointMapper_Ray_ArborX.cpp
 *
 */

#include "cl_MTK_QuadraturePointMapper_Ray_ArborX.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "cl_MTK_MappingResult.hpp"
#include "cl_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#include "cl_Matrix.hpp"
#include "cl_MTK_Ray_Line_Intersection.hpp"
#include "moris_typedefs.hpp"
#include "cl_Tracer.hpp"
#include "cl_MTK_Cell_Cluster.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Interpolation_Rule.hpp"
#include "cl_MTK_Space_Interpolator.hpp"
#include "cl_MTK_Surface_Mesh.hpp"
#include "fn_dot.hpp"
#include "fn_MTK_Param_Assert.hpp"
#include <set>
#include <cmath>
#include <algorithm>
#include <string>
#include "cl_MTK_Standin_Supply.hpp"
#include "cl_MTK_Standin_Side_Cluster.hpp"

namespace moris::mtk
{
    Cluster const *QuadraturePointMapper_ArborX::get_cluster( moris_index aMeshIndex, moris_index aClusterIndex ) const
    {
        MORIS_ASSERT( aMeshIndex >= 0 && aMeshIndex < static_cast< moris_index >( get_side_sets().size() )
                              && aClusterIndex >= 0,
                "QuadraturePointMapper_ArborX::get_cluster - invalid side-set or cluster index." );
        auto tNativeCount = get_side_sets()( aMeshIndex )->get_num_clusters_on_set();
        if ( aClusterIndex < (moris_index)tNativeCount )
        {
            return get_side_sets()( aMeshIndex )->get_clusters_by_index( aClusterIndex );
        }
        return mRemoteClusters.at( aMeshIndex )( aClusterIndex - tNativeCount );
    }

    Vector< Cluster const * > QuadraturePointMapper_ArborX::get_remote_clusters( moris_index aMeshIndex ) const
    {
        return mRemoteClusters.key_exists( aMeshIndex )
                     ? mRemoteClusters.find( aMeshIndex )
                     : Vector< Cluster const * >{};
    }

    void QuadraturePointMapper_ArborX::initialize_parallel_contact(
            Interpolation_Mesh *aIPMesh,
            real                aMaxNegativeRayLength,
            real                aMaxPositiveRayLength )
    {
        mIPMesh = aIPMesh;
        // Geometry-limited preload: only foreign side cells whose rank-level
        // side bbox can meet this rank's side bbox within the ray reach.
        // map() still narrow-supplies exact ray/box hits on every remap.
        real const tRayReach = std::max( std::abs( aMaxNegativeRayLength ), std::abs( aMaxPositiveRayLength ) );

        Vector< moris_index > tLocal;
        Matrix< DDRMat >      tLocalBBox( 1, 6, 0.0 );
        bool                  tHasLocal  = false;
        real                  tLMin[ 3 ] = { 1.0e30, 1.0e30, 1.0e30 };
        real                  tLMax[ 3 ] = { -1.0e30, -1.0e30, -1.0e30 };

        for ( uint tM = 0; tM < get_side_sets().size(); ++tM )
        {
            auto const *tSet = get_side_sets()( tM );
            for ( uint tC = 0; tC < tSet->get_num_clusters_on_set(); ++tC )
            {
                for ( auto const *tCell : tSet->get_clusters_by_index( tC )->get_primary_cells_in_cluster() )
                {
                    tLocal.push_back( tM );
                    tLocal.push_back( tCell->get_index() );
                    for ( auto const *tVertex : tCell->get_vertex_pointers() )
                    {
                        auto const tCoords = tVertex->get_coords();
                        uint const tDim    = tCoords.numel();
                        for ( uint tD = 0; tD < tDim && tD < 3; ++tD )
                        {
                            real const tX = tCoords( tD );
                            tLMin[ tD ]   = std::min( tLMin[ tD ], tX );
                            tLMax[ tD ]   = std::max( tLMax[ tD ], tX );
                        }
                        tHasLocal = true;
                    }
                }
            }
        }

        if ( tHasLocal )
        {
            for ( uint tD = 0; tD < 3; ++tD )
            {
                tLMin[ tD ] -= tRayReach;
                tLMax[ tD ] += tRayReach;
            }
            tLocalBBox( 0 ) = tLMin[ 0 ];
            tLocalBBox( 1 ) = tLMin[ 1 ];
            tLocalBBox( 2 ) = tLMin[ 2 ];
            tLocalBBox( 3 ) = tLMax[ 0 ];
            tLocalBBox( 4 ) = tLMax[ 1 ];
            tLocalBBox( 5 ) = tLMax[ 2 ];
        }
        else
        {
            tLocalBBox( 0 ) = 1.0e30;
            tLocalBBox( 1 ) = 1.0e30;
            tLocalBBox( 2 ) = 1.0e30;
            tLocalBBox( 3 ) = -1.0e30;
            tLocalBBox( 4 ) = -1.0e30;
            tLocalBBox( 5 ) = -1.0e30;
        }

        Matrix< IndexMat > tLocalCells( tLocal.size(), 1 );
        for ( uint tI = 0; tI < tLocal.size(); ++tI )
        {
            tLocalCells( tI ) = tLocal( tI );
        }
        Vector< Matrix< IndexMat > > tGatheredCells;
        gatherv_mats( tLocalCells, tGatheredCells );
        tGatheredCells.resize( par_size() );

        Vector< Matrix< DDRMat > > tGatheredBBoxes;
        gatherv_mats( tLocalBBox, tGatheredBBoxes );
        tGatheredBBoxes.resize( par_size() );

        arborx::distributed_cell_locator_map tCandidates;
        uint                                 tNumForeignCells = 0;
        for ( moris_index tR = 0; tR < par_size(); ++tR )
        {
            broadcast_mat( tGatheredCells( tR ), 0 );
            broadcast_mat( tGatheredBBoxes( tR ), 0 );
            if ( tR == par_rank() )
            {
                continue;
            }
            if ( !tHasLocal )
            {
                continue;
            }

            auto const &tBox = tGatheredBBoxes( tR );
            if ( tBox.numel() < 6 )
            {
                continue;
            }
            bool tIntersects = true;
            for ( uint tD = 0; tD < 3; ++tD )
            {
                if ( tBox( tD ) > tLMax[ tD ] || tBox( tD + 3 ) < tLMin[ tD ] )
                {
                    tIntersects = false;
                    break;
                }
            }
            if ( !tIntersects )
            {
                continue;
            }

            auto const &tCells = tGatheredCells( tR );
            for ( uint tI = 0; tI < tCells.numel(); tI += 2 )
            {
                tCandidates[ tR ][ tCells( tI ) ][ tCells( tI + 1 ) ] = {};
                ++tNumForeignCells;
            }
        }

        MORIS_LOG_SPEC( "Preload foreign side cells (ray-limited)", tNumForeignCells );
        acquire_stand_in_clusters( tCandidates );
    }

    MappingResult QuadraturePointMapper_ArborX::map(
            moris_index             aSourceMeshIndex,
            Matrix< DDRMat > const &aParametricCoordinates,
            real                    aMaxNegativeRayLength,
            real                    aMaxPositiveRayLength ) const
    {
        Tracer                tTracer( "Quadrature Point Mapper", "Map", "Map Quadrature Points" );
        Surface_Mesh const    tSurfaceMesh = get_surface_meshes()( aSourceMeshIndex );
        Side_Set const *const tSideSet     = get_side_sets()( aSourceMeshIndex );

        // all ranks must take the same path here: the distributed tree construction, the
        // distributed query, the stand-in supply and every Tracer sign-out are collective operations.
        // if the side set is empty on some ranks (partitioned interface), decide globally and
        // let every rank run the full path anyway.
        int tLocalHasClusters  = ( tSideSet->get_num_clusters_on_set() > 0 ) ? 1 : 0;
        int tGlobalHasClusters = max_all( tLocalHasClusters );

        if ( tGlobalHasClusters == 0 )
        {
            MORIS_LOG_WARNING( "Side set '%s' is empty on all ranks. Skipping it in Contact Detection", tSideSet->get_set_name().c_str() );
            return { aSourceMeshIndex, tSideSet->get_spatial_dim(), 0 };
        }

        if ( tLocalHasClusters == 0 )
        {
            MORIS_LOG_WARNING( "Side set '%s' is empty on rank %d. Participating with zero source points to keep collectives aligned",
                    tSideSet->get_set_name().c_str(),
                    moris::Logger::logger_par_rank() );
        }

        // initialize the mapping result with the correct size and the parametric coordinates and normals on each cell
        // every rank enters exactly one "Initialize Source Points" Tracer scope: signing in/out is
        // a collective communication operation, so a rank without clusters builds an empty result inside the same scope
        MappingResult tMappingResult( aSourceMeshIndex, tSideSet->get_spatial_dim(), 0 );
        if ( tLocalHasClusters > 0 )
        {
            tMappingResult = initialize_source_points( aSourceMeshIndex, aParametricCoordinates );
        }
        else
        {
            Tracer tEmptyInitTracer( "Quadrature Point Mapper", "Map", "Initialize Source Points" );
        }

        auto const &tBoxRayMap = moris::mtk::arborx::map_rays_to_boxes( tMappingResult, get_target_surface_meshes( aSourceMeshIndex ) );

        // narrow supply: fetch data bundles for foreign candidate cells, build stand-in clusters
        acquire_stand_in_clusters( tBoxRayMap );

        check_cell_intersections( tMappingResult, aMaxNegativeRayLength, aMaxPositiveRayLength, tBoxRayMap );


        return tMappingResult;
    }

    void QuadraturePointMapper_ArborX::acquire_stand_in_clusters( arborx::distributed_cell_locator_map const &aBoxRayMap ) const
    {
        // collect the foreign candidate cells (owner rank != my rank) from the box/ray map;
        // they are re-requested on every map() so stand-in geometry always reflects the
        // current deformed state (Newton remap)
        Vector< Standin_Bundle >                                        tRequests;
        std::set< std::tuple< moris_index, moris_index, moris_index > > tSeen;

        for ( auto const &[ tOwnerRank, tOwnerMeshes ] : aBoxRayMap )
        {
            if ( tOwnerRank == static_cast< moris_index >( moris::par_rank() ) )
            {
                continue;
            }
            for ( auto const &[ tMeshIdx, tCells ] : tOwnerMeshes )
            {
                for ( auto const &[ tCellGid, tPoints ] : tCells )
                {
                    auto tKey = std::make_tuple( tOwnerRank, tMeshIdx, tCellGid );
                    if ( !tSeen.insert( tKey ).second ) { continue; }

                    Standin_Bundle tReq;
                    tReq.mOwnerRank      = tOwnerRank;
                    tReq.mMeshIndex      = tMeshIdx;
                    tReq.mOwnerCellIndex = tCellGid;
                    tReq.mRequesterRank  = moris::par_rank();
                    tRequests.push_back( tReq );
                }
            }
        }

        // collective guard: every rank enters the exchange together
        int tLocalHas  = tRequests.empty() ? 0 : 1;
        int tGlobalHas = max_all( tLocalHas );
        if ( tGlobalHas == 0 )
        {
            return;
        }

        auto tBundles = Contact_Standin_Supply::exchange( tRequests, get_side_sets(), get_surface_meshes() );

        for ( auto const &tB : tBundles )
        {
            auto tKey = std::make_tuple( tB.mOwnerRank, tB.mMeshIndex, tB.mOwnerCellIndex );

            if ( mStandInRegistry.key_exists( tKey ) )
            {
                // stand-in already lives in the side set: refresh it with the current bundle
                mStandInRegistry.find( tKey )->refresh( tB );
                continue;
            }

            auto  tStandin                 = std::make_shared< Standin_Side_Cluster >( tB, mIPMesh );
            auto &tRemote                  = mRemoteClusters[ tB.mMeshIndex ];
            mStandInClusterIndices[ tKey ] = get_side_sets()( tB.mMeshIndex )->get_num_clusters_on_set() + tRemote.size();
            tStandin->set_local_indices( mNumLocalIGCells + mStandInRegistry.size(),
                    ( mIPMesh ? mIPMesh->get_num_elems() : 0 ) + mStandInRegistry.size() );
            tRemote.push_back( tStandin.get() );
            mStandInRegistry[ tKey ] = tStandin;
        }
    }

    void QuadraturePointMapper_ArborX::check_cell_intersections(
            MappingResult                              &aMappingResult,
            real                                        aMaxNegativeRayLength,
            real                                        aMaxPositiveRayLength,
            arborx::distributed_cell_locator_map const &aBoxRayMap ) const
    {
        // Refine ray/box hits with exact (possibly nonlinear) intersection checks.
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Check Cell Intersections" );
        // int    tProcRank                 = moris::Logger::logger_par_rank();
        size_t tNumRaysChecked     = 0;
        size_t tNumNonlinearChecks = 0;
        // double tTriangleCheckSeconds     = 0.0;
        // double tNonlinearRaytraceSeconds = 0.0;
        size_t tNumConvergedRays = 0;
        size_t tNumFailedRays    = 0;

        for ( auto const &[ tOwnerRank, tOwnerMeshes ] : aBoxRayMap )
        {
            // local candidates use the local surface mesh; foreign candidates (other owner rank)
            // resolve through the stand-in clusters built by the narrow supply above
            bool const tIsForeignOwner = ( tOwnerRank != static_cast< moris_index >( moris::par_rank() ) );

            for ( auto const &[ tTargetMeshIndex, tTargetCells ] : tOwnerMeshes )
            {
                // local surface mesh; foreign geometry comes from stand-in bundles (mesh may be absent locally)
                Surface_Mesh const *tTargetMesh = tIsForeignOwner ? nullptr : &get_surface_meshes()( tTargetMeshIndex );
                for ( auto const &[ tTargetCellIndex, tRayIndices ] : tTargetCells )
                {

                    moris_index tTargetIGCellIndex = tIsForeignOwner ? tTargetCellIndex : tTargetMesh->get_global_cell_index( tTargetCellIndex );

                    // Use side set to get the cluster for this cell (guard: foreign meshes may have no local side set)
                    const Side_Set *tSideSet =
                            ( tTargetMeshIndex < (moris_index)get_side_sets().size() ) ? get_side_sets()( tTargetMeshIndex ) : nullptr;
                    if ( tSideSet == nullptr )
                    {
                        continue;
                    }
                    const mtk::Cluster *tCluster                 = nullptr;
                    moris_index         tClusterIndex            = -1;
                    moris_index         tLeaderClusterLocalIndex = -1;
                    if ( tIsForeignOwner )
                    {
                        auto tKey = std::make_tuple( tOwnerRank, tTargetMeshIndex, tTargetCellIndex );
                        MORIS_ERROR( mStandInRegistry.key_exists( tKey ), "Missing requested remote contact cell" );
                        tCluster           = mStandInRegistry.find( tKey ).get();
                        tClusterIndex      = mStandInClusterIndices.at( tKey );
                        tTargetIGCellIndex = tCluster->get_primary_cells_in_cluster()( 0 )->get_index();
                        // A supplied stand-in represents exactly one primary cell.
                        tLeaderClusterLocalIndex = 0;
                    }
                    else
                    {
                        tClusterIndex            = tTargetMesh->get_cluster_of_cell( tTargetCellIndex );
                        tCluster                 = tSideSet->get_clusters_by_index( tClusterIndex );
                        tLeaderClusterLocalIndex = tTargetMesh->get_cluster_local_cell_index( tTargetCellIndex );
                    }
                    MORIS_ASSERT( tCluster != nullptr
                                          && tLeaderClusterLocalIndex >= 0
                                          && tLeaderClusterLocalIndex < (moris_index)tCluster->get_num_primary_cells()
                                          && tCluster->get_primary_cells_in_cluster()( tLeaderClusterLocalIndex )->get_index() == tTargetIGCellIndex,
                            "QuadraturePointMapper_ArborX::check_cell_intersections - cached target membership is invalid" );

                    // Now use this index for local coordinates
                    moris::Matrix< moris::DDRMat > tTargetLocalCoordinates;
                    if ( tCluster )
                    {
                        tTargetLocalCoordinates = tCluster->get_cell_local_coords_on_side_wrt_interp_cell( tLeaderClusterLocalIndex );
                    }
                    //  Get the interpolation cell from the cluster (skip if cluster not found)
                    if ( tCluster == nullptr )
                    {
                        continue;
                    }

                    // for a foreign cell the cluster found above is the stand-in from the narrow supply
                    Standin_Side_Cluster const *tStandinCluster =
                            dynamic_cast< Standin_Side_Cluster const * >( tCluster );
                    if ( tIsForeignOwner )
                    {
                        MORIS_ASSERT( tStandinCluster != nullptr, "foreign cell without its stand-in cluster" );
                    }

                    const mtk::Cell &tIPElement      = tCluster->get_interpolation_cell();
                    moris_index      tIPElementIndex = tIPElement.get_index();
                    // Get the local coordinates of the cell vertices
                    Matrix< DDRMat >      tIPElementVertices;
                    const mtk::Cell_Info *tIPInfo = tIPElement.get_cell_info();
                    tIPInfo->get_loc_coords_of_cell( tIPElementVertices );

                    // Get the displacement at the IP element nodes
                    // (foreign cells: the displacements ship with the stand-in bundle)
                    Matrix< DDRMat > tIPElementDisplacements;
                    if ( tStandinCluster != nullptr )
                    {
                        tIPElementDisplacements = tStandinCluster->get_ip_displacements();
                    }
                    else
                    {
                        auto tIt = tTargetMesh->mIPElementDisplacements.find( tIPElementIndex );
                        if ( tIt != tTargetMesh->mIPElementDisplacements.end() )
                        {
                            tIPElementDisplacements = tIt->second;
                        }
                        else
                        {
                            // If not found, fill with zeros
                            tIPElementDisplacements = Matrix< DDRMat >( tIPElementVertices.n_rows(), tIPElementVertices.n_cols(), 0.0 );
                        }
                    }

                    if ( tIPElementDisplacements.n_cols() > tIPElementVertices.n_cols() )
                    {
                        tIPElementDisplacements = tIPElementDisplacements( { 0, tIPElementDisplacements.n_rows() - 1 }, { 0, tIPElementVertices.n_cols() - 1 } );
                    }

                    Matrix< DDRMat > tActualCellCoordinates = tIPElement.get_vertex_coords();

                    // Geometry interpolator
                    Interpolation_Rule tGeomInterpRule(
                            tIPElement.get_geometry_type(),
                            Interpolation_Type::LAGRANGE,
                            tIPElement.get_cell_info()->get_cell_interpolation_order(),
                            Interpolation_Type::UNDEFINED,
                            Interpolation_Order::UNDEFINED );
                    Space_Interpolator tGeomSpaceInterpolator( tGeomInterpRule );
                    tGeomSpaceInterpolator.set_space_coeff( tActualCellCoordinates );      // Node physical coordinates
                    tGeomSpaceInterpolator.set_space_param_coeff( tIPElementVertices );    // Node parametric coordinates

                    // Field interpolator
                    Interpolation_Rule tFieldInterpRule(
                            tIPElement.get_geometry_type(),
                            Interpolation_Type::LAGRANGE,
                            tIPElement.get_cell_info()->get_cell_interpolation_order(),
                            Interpolation_Type::UNDEFINED,
                            Interpolation_Order::UNDEFINED );
                    Space_Interpolator tFieldSpaceInterpolator( tFieldInterpRule );
                    tFieldSpaceInterpolator.set_space_coeff( tIPElementDisplacements );     // Node physical coordinates
                    tFieldSpaceInterpolator.set_space_param_coeff( tIPElementVertices );    // Node parametric coordinates

                    Matrix< DDRMat > tTargetCellCoordinates;
                    if ( tStandinCluster != nullptr )
                    {
                        tTargetCellCoordinates = tStandinCluster->get_cell_coords();
                    }
                    else
                    {
                        tTargetCellCoordinates = tTargetMesh->get_vertex_coordinates_of_cell( tTargetCellIndex );
                    }

                    /* Because the segments will always be oriented in opposing directions (e.g. the vertices of each triangle will be ordered counter-clockwise),
                     * the parametric coordinate will also be measured in opposing directions.
                     *              2\
                     *              │  \  Source
                     *              │    \
                     *  Source      │      \
                     *  Param.      0────────1
                     *  Direction-- ──────────► xi
                     *
                     *
                     *  Target ---- ◄────────── xi
                     *  Param.      1────────0 --Segment Origin
                     *  Direction   │      /
                     *              │    /
                     *              │  /  Target
                     *              2/
                     */
                    Matrix< DDRMat > const tSegmentOrigin    = tTargetCellCoordinates.get_column( 0 );
                    Matrix< DDRMat > const tSegmentDirection = tTargetCellCoordinates.get_column( 1 ) - tSegmentOrigin;
                    Ray_Line_Intersection  tRayLineIntersection( tSegmentOrigin.n_rows() );
                    tRayLineIntersection.set_target_origin( tSegmentOrigin );
                    tRayLineIntersection.set_target_span( tSegmentDirection );

                    for ( size_t tI = 0; tI < tRayIndices.size(); ++tI )
                    {
                        tNumRaysChecked++;
                        auto             tRayIndex           = tRayIndices( tI );
                        Matrix< DDRMat > tRayOrigin          = aMappingResult.mSourcePhysicalCoordinateNonlinear.get_column( tRayIndex );
                        Matrix< DDRMat > tRayDirectionSource = aMappingResult.mNormalsNonlinear.get_column( tRayIndex );

                        tNumNonlinearChecks++;
                        tRayLineIntersection.perform_nonlinear_raytracing(
                                tGeomSpaceInterpolator,
                                tFieldSpaceInterpolator,
                                tRayOrigin,
                                tRayDirectionSource,
                                tTargetLocalCoordinates );

                        if ( tRayLineIntersection.has_intersection()
                                && tRayLineIntersection.get_signed_ray_length() > aMaxNegativeRayLength
                                && tRayLineIntersection.get_signed_ray_length() < aMaxPositiveRayLength
                                && ( tRayLineIntersection.get_signed_ray_length() < aMappingResult.mSignedDistance( tRayIndex ) || aMappingResult.mTargetCellIndices( tRayIndex ) == -1 ) )
                        {
                            tNumConvergedRays++;
                            bool             tPlotRays    = true;
                            Matrix< DDRMat > tTargetParam = tRayLineIntersection.get_intersection_parametric();
                            if ( tTargetParam.n_rows() == 2 )
                            {
                                assert_param_in_bounds_box( tTargetParam, "QuadraturePointMapper_ArborX::nonlinear_raytrace (box)" );
                            }
                            else if ( tTargetParam.n_rows() == 3 )
                            {
                                assert_param_in_bounds_simplex( tTargetParam, "QuadraturePointMapper_ArborX::nonlinear_raytrace (simplex)" );
                            }
                            aMappingResult.mTargetParametricCoordinate.set_column( tRayIndex, tTargetParam );

                            // Get the parametric coordinate of the Gauss point
                            Matrix< DDRMat > tTargetEtagp = aMappingResult.mTargetParametricCoordinate.get_column( tRayIndex );

                            if ( tTargetEtagp.n_rows() == 2 )
                            {
                                assert_param_in_bounds_box( tTargetEtagp, "QuadraturePointMapper_ArborX::before_set_space (box)" );
                            }
                            else if ( tTargetEtagp.n_rows() == 3 )
                            {
                                assert_param_in_bounds_simplex( tTargetEtagp, "QuadraturePointMapper_ArborX::before_set_space (simplex)" );
                            }

                            Interpolation_Rule tFacetInterpRule(
                                    tSideSet->get_auto_side_geometry_type( tCluster->get_primary_cells_in_cluster()( 0 )->get_geometry_type() ),
                                    Interpolation_Type::LAGRANGE,
                                    Interpolation_Order::LINEAR,
                                    Interpolation_Type::UNDEFINED,
                                    Interpolation_Order::UNDEFINED );

                            Space_Interpolator tFacetInterpolator( tFacetInterpRule );

                            // tTargetLocalCoordinates has rows = nodes, cols = parametric dims; transpose to (dim x nNodes)
                            Matrix< DDRMat > tTargetLocalCoordsTrans = trans( tTargetLocalCoordinates );
                            tFacetInterpolator.set_space_param_coeff( tTargetLocalCoordsTrans );
                            tFacetInterpolator.set_space( tTargetEtagp );

                            // Evaluate shape functions and interpolate the parametric coordinate along the side
                            Matrix< DDRMat > tTargetNrs  = trans( tFacetInterpolator.NXi() );
                            Matrix< DDRMat > tTargetRsgp = tTargetLocalCoordsTrans * tTargetNrs;
                            tGeomSpaceInterpolator.set_space( tTargetRsgp );
                            tFieldSpaceInterpolator.set_space( tTargetRsgp );
                            Matrix< DDRMat > tTargetYgp = trans( tGeomSpaceInterpolator.valx() + tFieldSpaceInterpolator.valx() );

                            aMappingResult.mTargetPhysicalCoordinate.set_column( tRayIndex, tTargetYgp );
                            aMappingResult.mSignedDistance( tRayIndex )       = tRayLineIntersection.get_signed_ray_length();
                            aMappingResult.mTargetSideSetIndices( tRayIndex ) = tTargetMeshIndex;
                            aMappingResult.mTargetCellIndices( tRayIndex )    = tIsForeignOwner ? tTargetIGCellIndex : tTargetMesh->get_global_cell_index( tTargetCellIndex );
                            aMappingResult.mTargetClusterIndex( tRayIndex )   = tIsForeignOwner ? tClusterIndex : tTargetMesh->get_cluster_of_cell( tTargetCellIndex );

                            if ( tPlotRays && aMappingResult.mTargetCellIndices( tRayIndex ) != -1 )
                            {
                                // sint             tNiter        = (sint)gLogger.get_iteration( "NonLinearAlgorithm", "Newton", "Solve", true );
                                Matrix< DDRMat > tRayCastPoint = tRayOrigin;
                                Matrix< DDRMat > tRayDir       = tRayLineIntersection.get_ray_direction_param();
                                Matrix< DDRMat > tTgtPoint     = tRayCastPoint + tRayDir;
                            }
                        }
                        else
                        {
                            tNumFailedRays++;
                        }
                    }
                }
            }
        }

        //         "Rank %d check_cell_intersections summary: rays=%zu nonlinear=%zu converged=%zu failed=%zu elapsed=%.6f s triangle_checks=%.6f s nonlinear_raytrace=%.6f s\n",
        //         tProcRank,
        //         tNumRaysChecked,
        //         tNumNonlinearChecks,
        //         tNumConvergedRays,
        //         tNumFailedRays,
        //         tElapsed.count(),
        //         tTriangleCheckSeconds,
        //         tNonlinearRaytraceSeconds );
    }

    Vector< std::pair< moris_index, Surface_Mesh > > QuadraturePointMapper_ArborX::get_target_surface_meshes( moris_index aSourceMeshIndex ) const
    {
        Vector< std::pair< moris_index, Surface_Mesh > > tTargetSurfaceMeshes;
        for ( auto const &[ tSourceCandidateIndex, tTargetCandidateIndex ] : get_candidate_pairs() )
        {
            if ( tSourceCandidateIndex == aSourceMeshIndex )
            {
                tTargetSurfaceMeshes.push_back( { tTargetCandidateIndex, get_surface_meshes()( tTargetCandidateIndex ) } );
            }
        }
        return tTargetSurfaceMeshes;
    }

}    // namespace moris::mtk
