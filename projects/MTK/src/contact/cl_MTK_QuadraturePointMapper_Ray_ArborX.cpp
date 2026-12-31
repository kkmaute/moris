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
#include "cl_Communication_Tools.hpp"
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

        // skip, if the side set is empty on all ranks; ranks without a part of it still take part in the search
        if ( max_all( tSideSet->get_num_clusters_on_set() ) == 0 )
        {
            MORIS_LOG_WARNING( "Side set '%s' is empty. Skipping it in Contact Detection", tSideSet->get_set_name().c_str() );
            return { aSourceMeshIndex, tSideSet->get_spatial_dim(), 0 };
        }

        // initialize the mapping result with the correct size and the parametric coordinates and normals on each cell
        MappingResult tMappingResult = initialize_source_points( aSourceMeshIndex, aParametricCoordinates );

        // find the facets whose bounding boxes are hit
        Vector< std::pair< moris_index, Surface_Mesh > > const tTargetMeshes = get_target_surface_meshes( aSourceMeshIndex );
        arborx::distributed_cell_locator_map                   tBoxRayMap;
        if ( par_size() == 1 )
        {
            tBoxRayMap[ par_rank() ] = arborx::map_rays_to_boxes( tMappingResult, tTargetMeshes );
        }
        else
        {
            tBoxRayMap = arborx::map_rays_to_distributed_boxes( tMappingResult, tTargetMeshes );
        }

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
            MappingResult                              &aMappingResult,
            real                                        aMaxNegativeRayLength,
            real                                        aMaxPositiveRayLength,
            arborx::distributed_cell_locator_map const &aBoxRayMap ) const
    {
        // Refine ArborX candidates against the displaced IP-element geometry.
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Check Cell Intersections" );

        // facets of other ranks are only available after an exchange, in which every rank has to take part
        std::map< Facet_Key, Remote_Facet > tRemoteFacets;
        if ( par_size() > 1 )
        {
            Vector< Facet_Key > tRequests;
            for ( auto const &[ tOwnerRank, tTargetMeshes ] : aBoxRayMap )
            {
                if ( tOwnerRank == par_rank() )
                {
                    continue;
                }
                for ( auto const &[ tTargetMeshIndex, tTargetCells ] : tTargetMeshes )
                {
                    for ( auto const &[ tTargetCellIndex, tRayIndices ] : tTargetCells )
                    {
                        tRequests.push_back( { tOwnerRank, tTargetMeshIndex, tTargetCellIndex } );
                    }
                }
            }
            tRemoteFacets = this->acquire_remote_facets( tRequests );
        }

        for ( auto const &[ tOwnerRank, tTargetMeshes ] : aBoxRayMap )
        {
            for ( auto const &[ tTargetMeshIndex, tTargetCells ] : tTargetMeshes )
            {
                Integration_Surface_Mesh const &tTargetMesh = get_surface_meshes()( tTargetMeshIndex );
                for ( auto const &[ tTargetCellIndex, tRayIndices ] : tTargetCells )
                {
                    Target_Facet tTarget;
                    if ( tOwnerRank == par_rank() )
                    {
                        tTarget.mCluster = tTargetMesh.get_facet_cluster( tTargetCellIndex );
                        if ( tTarget.mCluster == nullptr )
                        {
                            continue;
                        }
                        tTarget.mLocalIndex   = tTargetMesh.get_facet_cluster_local_index( tTargetCellIndex );
                        tTarget.mCoordinates  = tTargetMesh.get_all_vertex_coordinates_of_facet( tTargetCellIndex );
                        tTarget.mCellIndex    = tTargetMesh.get_global_cell_index( tTargetCellIndex );
                        tTarget.mClusterIndex = tTargetMesh.get_cluster_of_cell( tTargetCellIndex );

                        auto const &tDisplacements = tTargetMesh.get_ip_element_displacement();
                        auto const  tEntry         = tDisplacements.find( tTarget.mCluster->get_interpolation_cell().get_index() );
                        if ( tEntry != tDisplacements.end() )
                        {
                            tTarget.mIPDisplacements = &tEntry->second;
                        }
                    }
                    else
                    {
                        Remote_Facet const &tFacet = tRemoteFacets.at( { tOwnerRank, tTargetMeshIndex, tTargetCellIndex } );
                        tTarget.mCluster           = tFacet.mCluster;
                        tTarget.mIPDisplacements   = &tFacet.mCluster->get_ip_displacements();
                        tTarget.mCoordinates       = tFacet.mCluster->get_facet_coordinates();
                        tTarget.mCellIndex         = tFacet.mCellIndex;
                        tTarget.mClusterIndex      = tFacet.mClusterIndex;
                    }

                    this->intersect_target_facet( aMappingResult, aMaxNegativeRayLength, aMaxPositiveRayLength, tTargetMeshIndex, tTarget, tRayIndices );
                }
            }
        }
    }

    //----------------------------------------------------------------------------------------------------

    void QuadraturePointMapper_ArborX::intersect_target_facet(
            MappingResult               &aMappingResult,
            real                         aMaxNegativeRayLength,
            real                         aMaxPositiveRayLength,
            moris_index                  aTargetMeshIndex,
            Target_Facet const          &aTarget,
            Vector< moris_index > const &aRayIndices ) const
    {
        // Recover the target facet's coordinates in its parent interpolation cell.
        const Side_Set  *tSideSet                = get_side_sets()( aTargetMeshIndex );
        Matrix< DDRMat > tTargetLocalCoordinates = aTarget.mCluster->get_cell_local_coords_on_side_wrt_interp_cell( aTarget.mLocalIndex );
        const mtk::Cell &tIPElement              = aTarget.mCluster->get_interpolation_cell();

        Matrix< DDRMat >      tIPElementVertices;
        const mtk::Cell_Info *tIPInfo = tIPElement.get_cell_info();
        tIPInfo->get_loc_coords_of_cell( tIPElementVertices );

        Matrix< DDRMat > tIPElementDisplacements;
        if ( aTarget.mIPDisplacements != nullptr )
        {
            tIPElementDisplacements = *aTarget.mIPDisplacements;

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

        Matrix< DDRMat > const &tTargetCellCoordinates = aTarget.mCoordinates;
        Matrix< DDRMat > const  tSegmentOrigin         = tTargetCellCoordinates.get_column( 0 );
        Matrix< DDRMat > const  tSegmentDirection      = tTargetCellCoordinates.get_column( 1 ) - tSegmentOrigin;
        Ray_Line_Intersection   tRayLineIntersection( tSegmentOrigin.n_rows() );
        tRayLineIntersection.set_target_origin( tSegmentOrigin );
        tRayLineIntersection.set_target_span( tSegmentDirection );

        for ( size_t i = 0; i < aRayIndices.size(); ++i )
        {
            // Candidate lists contain global ray indices, not consecutive column numbers.
            auto             tRayIndex           = aRayIndices( i );
            Matrix< DDRMat > tRayOrigin          = aMappingResult.mSourcePhysicalCoordinateNonlinear.get_column( tRayIndex );
            Matrix< DDRMat > tRayDirectionSource = aMappingResult.mNormalsNonlinear.get_column( tRayIndex );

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
                Matrix< DDRMat > tTargetParam = tRayLineIntersection.get_intersection_parametric();
                if ( tSideSet->get_integration_cell_geometry_type() == Geometry_Type::TRI )
                {
                    assert_param_in_bounds_simplex( tTargetParam, "QuadraturePointMapper_ArborX::nonlinear_raytrace" );
                }
                else
                {
                    assert_param_in_bounds_box( tTargetParam, "QuadraturePointMapper_ArborX::nonlinear_raytrace" );
                }
                aMappingResult.mTargetParametricCoordinate.set_column( tRayIndex, tTargetParam );

                // Evaluate the hit in the displaced configuration used by the contact formulation.
                Matrix< DDRMat > tTargetEtagp = aMappingResult.mTargetParametricCoordinate.get_column( tRayIndex );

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

                aMappingResult.mTargetPhysicalCoordinate.set_column( tRayIndex, tTargetYgp );
                aMappingResult.mSignedDistance( tRayIndex )       = tRayLineIntersection.get_signed_ray_length();
                aMappingResult.mTargetSideSetIndices( tRayIndex ) = aTargetMeshIndex;

                aMappingResult.mTargetCellIndices( tRayIndex )  = aTarget.mCellIndex;
                aMappingResult.mTargetClusterIndex( tRayIndex ) = aTarget.mClusterIndex;
            }
        }
    }

    //----------------------------------------------------------------------------------------------------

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
