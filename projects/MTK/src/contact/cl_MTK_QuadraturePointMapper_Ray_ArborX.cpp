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
#include "fn_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#include "cl_MTK_MappingResult.hpp"
#include "cl_MTK_Ray_Line_Intersection.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Interpolation_Rule.hpp"
#include "cl_MTK_Space_Interpolator.hpp"
#include "fn_MTK_Param_Assert.hpp"
#include "moris_typedefs.hpp"
#include "cl_Tracer.hpp"

namespace moris::mtk
{
    MappingResult QuadraturePointMapper_ArborX::map(
            moris_index             aSourceMeshIndex,
            Matrix< DDRMat > const &aParametricCoordinates,
            real                    aMaxNegativeRayLength,
            real                    aMaxPositiveRayLength ) const
    {
        Tracer                tTracer( "Quadrature Point Mapper", "Map", "Map Quadrature Points" );
        Surface_Mesh const    tSurfaceMesh = get_surface_meshes()( aSourceMeshIndex );
        Side_Set const *const tSideSet     = get_side_sets()( aSourceMeshIndex );

        // skip, if the side set is empty
        if ( tSideSet->get_num_clusters_on_set() == 0 )
        {
            MORIS_LOG_WARNING( "Side set '%s' is empty. Skipping it in Contact Detection", tSideSet->get_set_name().c_str() );
            return { aSourceMeshIndex, tSideSet->get_spatial_dim(), 0 };
        }

        // initialize the mapping result with the correct size and the parametric coordinates and normals on each cell
        MappingResult tMappingResult = initialize_source_points( aSourceMeshIndex, aParametricCoordinates );
        auto const   &tBoxRayMap     = moris::mtk::arborx::map_rays_to_boxes( tMappingResult, get_target_surface_meshes( aSourceMeshIndex ) );

        // check the intersections of the rays with the target cells
        // since ArborX is only able to tell if a ray intersects with the bounding box of a cell, we need to check the intersection with the actual cell (e.g. line segment)
        check_cell_intersections( tMappingResult, aMaxNegativeRayLength, aMaxPositiveRayLength, tBoxRayMap );

        // auto const tMapEndTime = std::chrono::steady_clock::now();
        // auto const tMapSeconds = std::chrono::duration< double >( tMapEndTime - tMapStartTime ).count();
        //  std::fprintf( stdout,
        //          "Rank %d MTK raytrace timing [map_total] elapsed=%.6f s box_map=%.6f s\n",
        //          moris::Logger::logger_par_rank(),
        //          tMapSeconds,
        //          tBoxMapSeconds );

        return tMappingResult;
    }

    void QuadraturePointMapper_ArborX::check_cell_intersections(
            MappingResult                  &tMappingResult,
            real                            aMaxNegativeRayLength,
            real                            aMaxPositiveRayLength,
            arborx::cell_locator_map const &aBoxRayMap ) const
    {
        // Refine ArborX candidates against the displaced IP-element geometry.
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Check Cell Intersections" );
        for ( auto const &[ tTargetMeshIndex, tTargetCells ] : aBoxRayMap )
        {
            Integration_Surface_Mesh const &tTargetMesh = get_surface_meshes()( tTargetMeshIndex );
            for ( auto const &[ tTargetCellIndex, tRayIndices ] : tTargetCells )
            {
                moris_index const tGlobalTargetCellIndex = tTargetMesh.get_global_cell_index( tTargetCellIndex );

                // Recover the target facet's coordinates in its parent interpolation cell.
                const Side_Set     *tSideSet = get_side_sets()( tTargetMeshIndex );
                const mtk::Cluster *tCluster = nullptr;

                for ( uint iCluster = 0; iCluster < tSideSet->get_num_clusters_on_set(); ++iCluster )
                {
                    const mtk::Cluster *tCandidateCluster = tSideSet->get_clusters_by_index( iCluster );
                    auto                tPrimaryCells     = tCandidateCluster->get_primary_cells_in_cluster( mtk::Leader_Follower::LEADER );
                    for ( uint iC = 0; iC < tPrimaryCells.size(); ++iC )
                    {
                        if ( tPrimaryCells( iC )->get_index() == tGlobalTargetCellIndex )
                        {
                            tCluster = tCandidateCluster;
                            break;
                        }
                    }
                    if ( tCluster ) break;
                }

                moris_index aLeaderClusterLocalIndex = -1;
                if ( tCluster )
                {
                    auto tNumPrimaryCells = tCluster->get_num_primary_cells();
                    for ( uint iC = 0; iC < tNumPrimaryCells; ++iC )
                    {
                        Vector< moris::mtk::Cell const * > const &tPrimaryCellsInCluster = tCluster->get_primary_cells_in_cluster( mtk::Leader_Follower::LEADER );
                        if ( tPrimaryCellsInCluster( iC )->get_index() == tGlobalTargetCellIndex )
                        {
                            aLeaderClusterLocalIndex = iC;
                            break;
                        }
                    }
                }

                moris::Matrix< moris::DDRMat > tTargetLocalCoordinates;
                if ( tCluster )
                {
                    tTargetLocalCoordinates = tCluster->get_cell_local_coords_on_side_wrt_interp_cell( aLeaderClusterLocalIndex );
                }

                if ( tCluster == nullptr )
                {
                    continue;
                }
                const mtk::Cell &tIPElement      = tCluster->get_interpolation_cell();
                moris_index      tIPElementIndex = tIPElement.get_index();

                Matrix< DDRMat >      tIPElementVertices;
                const mtk::Cell_Info *tIPInfo = tIPElement.get_cell_info();
                tIPInfo->get_loc_coords_of_cell( tIPElementVertices );

                Matrix< DDRMat >                                 tIPElementDisplacements;
                std::map< moris_index, Matrix< DDRMat > > const &tIPElementDisplacementsMap = tTargetMesh.get_ip_element_displacement();
                auto                                             it                         = tIPElementDisplacementsMap.find( tIPElementIndex );
                if ( it != tIPElementDisplacementsMap.end() )
                {
                    tIPElementDisplacements = it->second;

                    if ( tIPElementDisplacements.n_cols() > tIPElementVertices.n_cols() )
                    {
                        tIPElementDisplacements = tIPElementDisplacements( { 0, tIPElementDisplacements.n_rows() - 1 }, { 0, tIPElementVertices.n_cols() - 1 } );
                    }
                }
                else
                {

                    tIPElementDisplacements = Matrix< DDRMat >( tIPElementVertices.n_rows(), tIPElementVertices.n_cols(), 0.0 );
                }

                Matrix< DDRMat > tActualCellCoordinates = tIPElement.get_vertex_coords();

                // Interpolate geometry and displacement with the same order as the parent cell.
                Interpolation_Rule tGeomInterpRule(
                        tIPElement.get_geometry_type(),
                        Interpolation_Type::LAGRANGE,
                        tIPElement.get_cell_info()->get_cell_interpolation_order(),
                        Interpolation_Type::UNDEFINED,
                        Interpolation_Order::UNDEFINED );
                Space_Interpolator tGeomSpaceInterpolator( tGeomInterpRule );
                tGeomSpaceInterpolator.set_space_coeff( tActualCellCoordinates );
                tGeomSpaceInterpolator.set_space_param_coeff( tIPElementVertices );

                Interpolation_Rule tFieldInterpRule(
                        tIPElement.get_geometry_type(),
                        Interpolation_Type::LAGRANGE,
                        tIPElement.get_cell_info()->get_cell_interpolation_order(),
                        Interpolation_Type::UNDEFINED,
                        Interpolation_Order::UNDEFINED );
                Space_Interpolator tFieldSpaceInterpolator( tFieldInterpRule );
                tFieldSpaceInterpolator.set_space_coeff( tIPElementDisplacements );
                tFieldSpaceInterpolator.set_space_param_coeff( tIPElementVertices );

                Matrix< DDRMat > const tTargetCellCoordinates = tTargetMesh.get_all_vertex_coordinates_of_facet( tTargetCellIndex );
                Matrix< DDRMat > const tSegmentOrigin    = tTargetCellCoordinates.get_column( 0 );
                Matrix< DDRMat > const tSegmentDirection = tTargetCellCoordinates.get_column( 1 ) - tSegmentOrigin;
                Ray_Line_Intersection  tRayLineIntersection( tSegmentOrigin.n_rows() );
                tRayLineIntersection.set_target_origin( tSegmentOrigin );
                tRayLineIntersection.set_target_span( tSegmentDirection );

                for ( size_t i = 0; i < tRayIndices.size(); ++i )
                {
                    // Candidate lists contain global ray indices, not consecutive column numbers.
                    auto             tRayIndex           = tRayIndices( i );
                    Matrix< DDRMat > tRayOrigin           = tMappingResult.mSourcePhysicalCoordinateNonlinear.get_column( tRayIndex );
                    Matrix< DDRMat > tRayDirectionSource = tMappingResult.mNormalsNonlinear.get_column( tRayIndex );

                    tRayLineIntersection.perform_nonlinear_raytracing(
                            tGeomSpaceInterpolator,
                            tFieldSpaceInterpolator,
                            tRayOrigin,
                            tRayDirectionSource,
                            tTargetLocalCoordinates );

                    if ( tRayLineIntersection.has_intersection()
                            && tRayLineIntersection.get_signed_ray_length() > aMaxNegativeRayLength
                            && tRayLineIntersection.get_signed_ray_length() < aMaxPositiveRayLength
                            && ( tRayLineIntersection.get_signed_ray_length() < tMappingResult.mSignedDistance( tRayIndex ) || tMappingResult.mTargetCellIndices( tRayIndex ) == -1 ) )
                    {
                        Matrix< DDRMat > tTargetParam = tRayLineIntersection.get_intersection_parametric();
                        if ( tSideSet->get_integration_cell_geometry_type() == Geometry_Type::TRI )
                        {
                            assert_param_in_bounds_simplex( tTargetParam, "QuadraturePointMapper_ArborX::nonlinear_raytrace" );
                        }
                        else
                        {
                            assert_param_in_bounds_box( tTargetParam, "QuadraturePointMapper_ArborX::nonlinear_raytrace" );
                        }
                        tMappingResult.mTargetParametricCoordinate.set_column( tRayIndex, tTargetParam );

                        // Evaluate the hit in the displaced configuration used by the contact formulation.
                        Matrix< DDRMat > tTargetEtagp = tMappingResult.mTargetParametricCoordinate.get_column( tRayIndex );

                        Interpolation_Rule tFacetInterpRule(
                                tSideSet->get_integration_cell_geometry_type(),
                                Interpolation_Type::LAGRANGE,
                                Interpolation_Order::LINEAR,
                                Interpolation_Type::UNDEFINED,
                                Interpolation_Order::UNDEFINED );

                        Space_Interpolator tFacetInterpolator( tFacetInterpRule );

                        Matrix< DDRMat > tTargetLocalCoordsTrans = trans( tTargetLocalCoordinates );
                        tFacetInterpolator.set_space_param_coeff( tTargetLocalCoordsTrans );
                        tFacetInterpolator.set_space( tTargetEtagp );

                        Matrix< DDRMat > tTargetNrs  = trans( tFacetInterpolator.NXi() );
                        Matrix< DDRMat > tTargetRsgp = tTargetLocalCoordsTrans * tTargetNrs;
                        tGeomSpaceInterpolator.set_space( tTargetRsgp );
                        tFieldSpaceInterpolator.set_space( tTargetRsgp );
                        Matrix< DDRMat > tTargetYgp = trans( tGeomSpaceInterpolator.valx() + tFieldSpaceInterpolator.valx() );

                        tMappingResult.mTargetPhysicalCoordinate.set_column( tRayIndex, tTargetYgp );
                        tMappingResult.mSignedDistance( tRayIndex )       = tRayLineIntersection.get_signed_ray_length();
                        tMappingResult.mTargetSideSetIndices( tRayIndex ) = tTargetMeshIndex;

                        tMappingResult.mTargetCellIndices( tRayIndex )  = tTargetMesh.get_global_cell_index( tTargetCellIndex );
                        tMappingResult.mTargetClusterIndex( tRayIndex ) = tTargetMesh.get_cluster_of_cell( tTargetCellIndex );
                    }
                }
            }
        }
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
