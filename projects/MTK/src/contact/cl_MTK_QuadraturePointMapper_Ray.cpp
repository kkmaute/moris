/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_QuadraturePointMapper_Ray.cpp
 *
 */
#include <utility>
#include "cl_MTK_Interpolation_Rule.hpp"
#include "cl_MTK_Integration_Rule.hpp"
#include "cl_MTK_Integrator.hpp"
#include "cl_MTK_Enums.hpp"
#include "fn_assert.hpp"
#include "cl_Vector.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"
#include "cl_MTK_Standin_Supply.hpp"
#include "cl_Matrix.hpp"
#include "cl_Json_Object.hpp"
#include "cl_MTK_MappingResult.hpp"
#include "cl_MTK_Space_Interpolator.hpp"
#include "cl_MTK_Integration_Mesh.hpp"
#include "fn_MTK_Integration_Surface_Mesh_Factory.hpp"
#include "cl_MTK_Integration_Surface_Mesh.hpp"
#include "cl_MTK_QuadraturePointMapper.hpp"
#include "cl_MTK_QuadraturePointMapper_Ray.hpp"
#include "cl_Tracer.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "fn_dot.hpp"
#include <iostream>
#include "fn_MTK_Param_Assert.hpp"
namespace moris::mtk
{
    QuadraturePointMapper_Ray::QuadraturePointMapper_Ray(
            Integration_Mesh                                      *aIGMesh,
            Vector< Side_Set const * >                            &aSideSets,
            Vector< std::pair< moris_index, moris_index > > const &aCandidatePairs )
            : QuadraturePointMapper( aIGMesh, aSideSets, aCandidatePairs )
            , mSurfaceMeshes( initialize_surface_meshes( aIGMesh, aSideSets ) )
            , mReferenceSurfaceMeshes( mSurfaceMeshes )    // copy the surface meshes to the reference meshes
            , mIGMesh( aIGMesh )
    {
    }

    void QuadraturePointMapper_Ray::write_surface_mesh_json() const
    {
        Json  tSurfaceMeshes;
        auto &tMeshes = tSurfaceMeshes.put_child( "surface_meshes", Json() );
        for ( auto const &tSurfaceMesh : mSurfaceMeshes )
        {
            tMeshes.push_back( { "", tSurfaceMesh.to_json() } );
        }
        uint const  tIteration = gLogger.get_iteration( "NonLinearAlgorithm", "Newton", "Solve" );
        std::string tFileName  = "surface_meshes_" + std::to_string( tIteration ) + ".json";
        write_json( tFileName, tSurfaceMeshes );
    }

    Vector< Integration_Surface_Mesh > QuadraturePointMapper_Ray::initialize_surface_meshes(
            Integration_Mesh const           *aIGMesh,
            Vector< Side_Set const * > const &aSideSets )
    {
        Vector< Integration_Surface_Mesh > tSurfaceMeshes;
        for ( auto const &tSideSet : aSideSets )
        {
            // initialize one surface mesh per side set
            Vector< mtk::Side_Set const * > tSideSetCast{ tSideSet };
            Integration_Surface_Mesh_Data   tData( aIGMesh, tSideSetCast );
            Integration_Surface_Mesh        tSurfaceMesh( tData );
            tSurfaceMeshes.push_back( tSurfaceMesh );
            // tSurfaceMesh.write_to_file( "surface_mesh_" + tSideSet->get_set_name() + std::to_string( gLogger.iter ) + ".obj" );
        }

        return tSurfaceMeshes;
    }

    MappingResult QuadraturePointMapper_Ray::initialize_source_points( moris_index aSourceMeshIndex, Matrix< DDRMat > const &aParametricCoordinates ) const
    {
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Initialize Source Points" );
        MORIS_ASSERT( aSourceMeshIndex < static_cast< moris_index >( get_surface_meshes().size() ), "QuadraturePointMapper_Ray::initialize_source_points: Source mesh index %d out of range.", aSourceMeshIndex );
        Integration_Surface_Mesh const &tSurfaceMesh          = get_surface_meshes()( aSourceMeshIndex );
        Integration_Surface_Mesh const &tReferenceSurfaceMesh = get_reference_surface_meshes()( aSourceMeshIndex );
        Side_Set const                 *tSideSet              = get_side_sets()( aSourceMeshIndex );

        Interpolation_Rule const tInterpolationRule(
                tSideSet->get_integration_cell_geometry_type(),
                Interpolation_Type::LAGRANGE,
                Interpolation_Order::LINEAR,
                Interpolation_Type::UNDEFINED,
                Interpolation_Order::UNDEFINED );

        Space_Interpolator tInterpolator( tInterpolationRule );
        uint const         tDim            = tSideSet->get_spatial_dim();
        uint const         tNumCells       = tSurfaceMesh.get_number_of_facets();
        uint const         tNumRaysPerCell = aParametricCoordinates.n_cols();
        uint const         tTotalNumPoints = tNumCells * tNumRaysPerCell;

        MappingResult tMappingResult( aSourceMeshIndex, tDim, tTotalNumPoints );

        // Reuse the stored normals for all source facets.
        Matrix< DDRMat > const &tNormals          = tSurfaceMesh.get_all_facet_normals();
        Matrix< DDRMat > const &tReferenceNormals = tReferenceSurfaceMesh.get_all_facet_normals();

        for ( moris_index iCell = 0; iCell < static_cast< moris_index >( tNumCells ); iCell++ )
        {
            Matrix< DDRMat > const tVertexCoordinates      = tSurfaceMesh.get_all_vertex_coordinates_of_facet( iCell );
            const mtk::Cluster    *tCluster                = tSurfaceMesh.get_facet_cluster( iCell );
            const uint             tSourceCellLocalIndex   = tSurfaceMesh.get_facet_cluster_local_index( iCell );
            Matrix< DDRMat >       tSourceLocalCoordinates = tCluster->get_cell_local_coords_on_side_wrt_interp_cell( tSourceCellLocalIndex );

            // Get the physical coordinates of the cell vertices (x,y,z)
            const mtk::Cell      &tIPElement      = tCluster->get_interpolation_cell();
            moris_index           tIPElementIndex = tIPElement.get_index();
            Matrix< DDRMat >      tIPElementVertices;
            const mtk::Cell_Info *tIPInfo = tIPElement.get_cell_info();
            tIPInfo->get_loc_coords_of_cell( tIPElementVertices );
            Matrix< DDRMat > tActualCellCoordinates = tIPElement.get_vertex_coords();

            // Space Interpolator for the geometry of the source cell
            Interpolation_Rule tGeomInterpRule(
                    tIPElement.get_geometry_type(),
                    Interpolation_Type::LAGRANGE,
                    tIPElement.get_cell_info()->get_cell_interpolation_order(),
                    Interpolation_Type::UNDEFINED,
                    Interpolation_Order::UNDEFINED );
            Space_Interpolator tGeomSpaceInterpolator( tGeomInterpRule );
            tGeomSpaceInterpolator.set_space_coeff( tActualCellCoordinates );
            tGeomSpaceInterpolator.set_space_param_coeff( tIPElementVertices );

            Matrix< DDRMat >                                 tIPElementDisplacements;
            std::map< moris_index, Matrix< DDRMat > > const &tIPElementDisplacementsMap = tSurfaceMesh.get_ip_element_displacement();
            auto                                             tIt                        = tIPElementDisplacementsMap.find( tIPElementIndex );

            if ( tIt != tIPElementDisplacementsMap.end() )
            {
                tIPElementDisplacements = tIt->second;
            }
            else
            {
                tIPElementDisplacements = Matrix< DDRMat >( tIPElementVertices.n_rows(), tIPElementVertices.n_cols(), 0.0 );
            }

            // Space Interpolator for the displacements of the source cell
            Interpolation_Rule tFieldInterpRule(
                    tIPElement.get_geometry_type(),
                    Interpolation_Type::LAGRANGE,
                    tIPElement.get_cell_info()->get_cell_interpolation_order(),
                    Interpolation_Type::UNDEFINED,
                    Interpolation_Order::UNDEFINED );
            Space_Interpolator tFieldSpaceInterpolator( tFieldInterpRule );
            tFieldSpaceInterpolator.set_space_coeff( tIPElementDisplacements );     // Node physical coordinates
            tFieldSpaceInterpolator.set_space_param_coeff( tIPElementVertices );    // Node parametric coordinates

            moris_index const tStartIndex = iCell * tNumRaysPerCell;
            for ( uint iPoint = 0; iPoint < tNumRaysPerCell; iPoint++ )
            {
                moris_index const tRayIndex = tStartIndex + iPoint;

                // Set the parametric coordinate of the interpolator and get the values of the shape functions
                tInterpolator.set_space( aParametricCoordinates.get_column( iPoint ) );
                Matrix< DDRMat > const tNXi = trans( tInterpolator.NXi() );

                Matrix< DDRMat > tSourceEtagp = aParametricCoordinates.get_column( iPoint );

                // Build a Lagrange interpolator along the Source local coordinates on the side
                Interpolation_Rule tFacetInterpRule(
                        tSideSet->get_integration_cell_geometry_type(),
                        Interpolation_Type::LAGRANGE,
                        Interpolation_Order::LINEAR,
                        Interpolation_Type::UNDEFINED,
                        Interpolation_Order::UNDEFINED );

                Space_Interpolator tFacetInterpolator( tFacetInterpRule );

                // tSourceLocalCoordinates has rows = nodes, cols = parametric dims; transpose to (dim x nNodes)
                Matrix< DDRMat > tSourceLocalCoordsTrans = trans( tSourceLocalCoordinates );
                tFacetInterpolator.set_space_param_coeff( tSourceLocalCoordsTrans );
                if ( tSideSet->get_integration_cell_geometry_type() == Geometry_Type::TRI )
                {
                    assert_param_in_bounds_simplex( tSourceEtagp, "QuadraturePointMapper_Ray::source_eta" );
                }
                else
                {
                    assert_param_in_bounds_box( tSourceEtagp, "QuadraturePointMapper_Ray::source_eta" );
                }
                tFacetInterpolator.set_space( tSourceEtagp );

                // Evaluate shape functions and interpolate the parametric coordinate along the side
                Matrix< DDRMat > tSourceNRsgp = trans( tFacetInterpolator.NXi() );
                Matrix< DDRMat > tSourceRsgp  = tSourceLocalCoordsTrans * tSourceNRsgp;

                // The bounds depend on the shape of the interpolation cell and not on its dimension
                if ( tIPElement.get_geometry_type() == Geometry_Type::TRI or tIPElement.get_geometry_type() == Geometry_Type::TET )
                {
                    assert_param_in_bounds_simplex( tSourceRsgp, "QuadraturePointMapper_Ray::source_rs_interp (simplex)" );
                }
                else
                {
                    assert_param_in_bounds_box( tSourceRsgp, "QuadraturePointMapper_Ray::source_rs_interp (box)" );
                }

                tGeomSpaceInterpolator.set_space_time( tSourceRsgp );
                tFieldSpaceInterpolator.set_space( tSourceRsgp );
                Matrix< DDRMat > tSourceYgp = tGeomSpaceInterpolator.valx() + tFieldSpaceInterpolator.valx();

                // Compute chain rule factors in matrix form
                Matrix< DDRMat > tSourcedNrsdXi = trans( tFacetInterpolator.dNdXi() );
                Matrix< DDRMat > tSourcedrsdXi  = tSourceLocalCoordsTrans * tSourcedNrsdXi;

                // Derivatives with respect to r and s
                Matrix< DDRMat > tSourcedNXgpdrs = tGeomSpaceInterpolator.dNdXi();
                Matrix< DDRMat > tSourceIGNodes  = tGeomSpaceInterpolator.get_space_coeff();

                // dX/dr and dX/ds are rows; transpose to get the facet tangents as columns
                Matrix< DDRMat > tSourcedXgpdrs = tSourcedNXgpdrs * tSourceIGNodes;
                Matrix< DDRMat > tSourcedXgpdXi = trans( tSourcedXgpdrs ) * tSourcedrsdXi;

                // // Displacement derivatives
                Matrix< DDRMat > tSourcedNUgpdr = tFieldSpaceInterpolator.dNdXi();
                Matrix< DDRMat > tSourceUHat    = tFieldSpaceInterpolator.get_space_coeff();
                Matrix< DDRMat > tSourcedUgpdrs = tSourcedNUgpdr * tSourceUHat;
                Matrix< DDRMat > tSourcedUgpdXi = trans( trans( tSourcedrsdXi ) * tSourcedUgpdrs );

                // compute derivatives along IG element side
                // const Matrix< DDRMat > tSourcedXgpdXi = trans( tSourcedNXgpdXi * tSourceLocalCoordinates );
                // const Matrix< DDRMat > tSourcedRgpdXi = tSourcedNXgpdXi * tSourceIGNodesParam;
                // const Matrix< DDRMat > tSourcedUgpdr  = tSourcedNUgpdr * tSourceUHat;
                // const Matrix< DDRMat > tSourcedUgpdXi = trans( tSourcedRgpdXi * tSourcedUgpdr );

                // Compute normal based on dimension
                Matrix< DDRMat > tSourceNormalTilde;
                Matrix< DDRMat > aSourceRefNormal;
                uint             tSpaceDim = tSourcedXgpdXi.n_rows();

                if ( tSpaceDim == 2 )
                {
                    // For 2D, the normal is the rotated tangent
                    const Matrix< DDRMat > RotMat = { { 0, 1 }, { -1, 0 } };
                    tSourceNormalTilde            = RotMat * ( tSourcedXgpdXi + tSourcedUgpdXi );
                    aSourceRefNormal              = RotMat * tSourcedXgpdXi;
                    aSourceRefNormal              = 1.0 / norm( aSourceRefNormal ) * aSourceRefNormal;
                }
                else    // 3D
                {
                    // For 3D, compute normal as cross product
                    Matrix< DDRMat > tDxDxi  = tSourcedXgpdXi.get_column( 0 );
                    Matrix< DDRMat > tDxDeta = ( tSourcedXgpdXi.n_cols() > 1 ) ? tSourcedXgpdXi.get_column( 1 ) : Matrix< DDRMat >( tSpaceDim, 1, 0.0 );
                    aSourceRefNormal         = { { tDxDxi( 1 ) * tDxDeta( 2 ) - tDxDxi( 2 ) * tDxDeta( 1 ) },
                                { tDxDxi( 2 ) * tDxDeta( 0 ) - tDxDxi( 0 ) * tDxDeta( 2 ) },
                                { tDxDxi( 0 ) * tDxDeta( 1 ) - tDxDxi( 1 ) * tDxDeta( 0 ) } };
                    aSourceRefNormal         = 1.0 / norm( aSourceRefNormal ) * aSourceRefNormal;

                    Matrix< DDRMat > tDxDxiDef  = tDxDxi + tSourcedUgpdXi.get_column( 0 );
                    Matrix< DDRMat > tDxDetaDef = ( tSourcedUgpdXi.n_cols() > 1 ) ? tDxDeta + tSourcedUgpdXi.get_column( 1 ) : tDxDeta;
                    tSourceNormalTilde          = { { tDxDxiDef( 1 ) * tDxDetaDef( 2 ) - tDxDxiDef( 2 ) * tDxDetaDef( 1 ) },
                                 { tDxDxiDef( 2 ) * tDxDetaDef( 0 ) - tDxDxiDef( 0 ) * tDxDetaDef( 2 ) },
                                 { tDxDxiDef( 0 ) * tDxDetaDef( 1 ) - tDxDxiDef( 1 ) * tDxDetaDef( 0 ) } };
                }

                const real       tNtildeSquared   = dot( tSourceNormalTilde, tSourceNormalTilde );
                const real       tNtildeOm12      = 1.0 / std::sqrt( tNtildeSquared );
                Matrix< DDRMat > tNormalNonlinear = tNtildeOm12 * tSourceNormalTilde;

                // DEBUG OUTPUT
                // sint              tNiter    = (sint)gLogger.get_iteration( "NonLinearAlgorithm", "Newton", "Solve", true );
                // if ( x0( 0 ) == 4.117391304347825e-01 && tNiter == 36 )
                // {
                //     PRINT( tSourceUHat );
                //     PRINT( tSourcedXgpdXi );
                //     PRINT( tSourcedNUgpdr );
                //     PRINT( tSourcedUgpdXi );
                //     PRINT( tSourceNormalTilde );
                //     PRINT( aSourceRefNormal );
                //     std::cerr << tNtildeSquared << std::endl;
                //     std::cerr << tNtildeOm12 << std::endl;
                //     PRINT( ray_direction );
                //     PRINT( tFieldSpaceInterpolator.dNdXi() );
                // }

                tMappingResult.mSourceCellIndex( tRayIndex )    = tSurfaceMesh.get_global_cell_index( iCell );
                tMappingResult.mSourceClusterIndex( tRayIndex ) = tSurfaceMesh.get_cluster_of_cell( iCell );

                // get the interpolated coordinates and normals of the parametric point
                tMappingResult.mSourcePhysicalCoordinate.set_column( tRayIndex, tVertexCoordinates * tNXi );
                tMappingResult.mNormals.set_column( tStartIndex + iPoint, tNormals.get_column( iCell ) );    // use tRayIndex
                tMappingResult.mReferenceNormals.set_column( tStartIndex + iPoint, tReferenceNormals.get_column( iCell ) );
                tMappingResult.mNormalsNonlinear.set_column( tRayIndex, tNormalNonlinear );
                tMappingResult.mSourcePhysicalCoordinateNonlinear.set_column( tRayIndex, trans( tSourceYgp ) );
            }
        }
        return tMappingResult;
    }

    void QuadraturePointMapper_Ray::update_ip_element_displacements( std::vector< std::tuple< moris_index, Matrix< DDRMat > > > const &aIPElementDisplacements )
    {
        // Cache IP element displacement matrices on each surface mesh.
        Tracer tTracer( "Quadrature Point Mapper", "Update Facet Displacements", "Update" );

        // Keep the last displacement for each IP element across all FEM sets.
        std::map< moris_index, const Matrix< DDRMat > * > tDisplacements;
        for ( const auto &[ tIndex, tDisplacement ] : aIPElementDisplacements )
        {
            tDisplacements[ tIndex ] = &tDisplacement;
        }

        for ( auto &tSurfaceMesh : mSurfaceMeshes )
        {
            for ( const auto &[ iCellIndex, iDispMat ] : tDisplacements )
            {
                tSurfaceMesh.set_ip_element_displacement( iCellIndex, *iDispMat );
            }

            tSurfaceMesh.refresh_derived_quantities();
        }
    }

    //----------------------------------------------------------------------------------------------------

    bool QuadraturePointMapper_Ray::is_remote_cluster( moris_index aMeshIndex, moris_index aClusterIndex ) const
    {
        return aClusterIndex >= static_cast< moris_index >( get_side_sets()( aMeshIndex )->get_num_clusters_on_set() );
    }

    //----------------------------------------------------------------------------------------------------

    Cluster const *QuadraturePointMapper_Ray::get_cluster( moris_index aMeshIndex, moris_index aClusterIndex ) const
    {
        Side_Set const *tSideSet = get_side_sets()( aMeshIndex );
        if ( !this->is_remote_cluster( aMeshIndex, aClusterIndex ) )
        {
            return tSideSet->get_clusters_by_index( aClusterIndex );
        }
        return mRemoteClusters( aClusterIndex - tSideSet->get_num_clusters_on_set() ).get();
    }

    //----------------------------------------------------------------------------------------------------

    std::map< QuadraturePointMapper_Ray::Facet_Key, QuadraturePointMapper_Ray::Remote_Facet >
    QuadraturePointMapper_Ray::acquire_remote_facets( Vector< Facet_Key > const &aFacets ) const
    {
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Acquire Facets of Other Ranks" );

        // ask the owners for the current state of the facets
        Vector< Standin_Bundle > tRequests;
        tRequests.reserve( aFacets.size() );
        for ( auto const &[ tOwnerRank, tMeshIndex, tFacetIndex ] : aFacets )
        {
            Standin_Bundle tRequest;
            tRequest.mOwnerRank       = tOwnerRank;
            tRequest.mRequesterRank   = par_rank();
            tRequest.mMeshIndex       = tMeshIndex;
            tRequest.mOwnerFacetIndex = tFacetIndex;
            tRequests.push_back( tRequest );
        }
        Vector< Standin_Bundle > const tBundles = Contact_Standin_Supply::exchange( tRequests, mSurfaceMeshes );

        // create clusters for new facets and update the known ones
        std::map< Facet_Key, Remote_Facet > tFacets;
        for ( Standin_Bundle const &tBundle : tBundles )
        {
            Facet_Key const tKey{ tBundle.mOwnerRank, tBundle.mMeshIndex, tBundle.mOwnerFacetIndex };

            // indices beyond those of this rank identify the facets of other ranks
            auto const [ tEntry, tIsNew ] = mRemoteClusterPositions.try_emplace( tKey, mRemoteClusters.size() );
            moris_index const tPosition   = tEntry->second;
            moris_index const tCellIndex  = mIGMesh->get_num_elems() + tPosition;
            if ( tIsNew )
            {
                moris_index const tIPCellIndex = ( mIPMesh == nullptr ? 0 : mIPMesh->get_num_elems() ) + tPosition;
                mRemoteClusters.emplace_back( std::make_unique< Standin_Side_Cluster >( tBundle, tCellIndex, tIPCellIndex, mIPMesh ) );
            }
            else
            {
                mRemoteClusters( tPosition )->refresh( tBundle );
            }

            Remote_Facet &tFacet = tFacets[ tKey ];
            tFacet.mCluster      = mRemoteClusters( tPosition ).get();
            tFacet.mCellIndex    = tCellIndex;
            tFacet.mClusterIndex = get_side_sets()( tBundle.mMeshIndex )->get_num_clusters_on_set() + tPosition;
        }
        return tFacets;
    }
}    // namespace moris::mtk
