/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 */

#include "cl_Vector.hpp"
#include "catch.hpp"
#ifdef MORIS_HAVE_ARBORX
#include "cl_MTK_Surface_Mesh.hpp"
#include "cl_MTK_Ray_Line_Intersection.hpp"
#include "cl_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#include "cl_MTK_Vertex_DataBase.hpp"
#include "cl_MTK_Cell_DataBase.hpp"
#include "cl_MTK_Cell_Cluster_DataBase.hpp"
#include "cl_MTK_Side_Cluster_DataBase.hpp"
#include "cl_MTK_Standin_Side_Cluster.hpp"
#include "cl_MTK_Standin_Supply.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Interpolation_Rule.hpp"
#include "cl_MTK_Space_Interpolator.hpp"
#include "fn_trans.hpp"
#include <algorithm>
#include <cmath>
#include <memory>

namespace moris::mtk
{
    namespace
    {
        Standin_Bundle lookup_bundle( uint aDim, moris_index aIg, moris_index aIp )
        {
            Standin_Bundle tB;
            tB.mOwnerRank        = 0;
            tB.mRequesterRank    = 0;
            tB.mMeshIndex        = 0;
            tB.mOwnerCellIndex   = aIg;
            tB.mPrimaryCellId    = aIg + 1;
            tB.mIpCellIndex      = aIp;
            tB.mIpCellId         = aIp + 1;
            tB.mSideOrdinal      = 0;
            tB.mDim              = aDim;
            tB.mNumCellVerts     = aDim + 1;
            tB.mNumFacetVerts    = aDim;
            tB.mNumIpVerts       = aDim == 2 ? 4 : 8;
            tB.mGeomType         = (int)( aDim == 2 ? Geometry_Type::QUAD : Geometry_Type::HEX );
            tB.mPrimGeomType     = (int)( aDim == 2 ? Geometry_Type::TRI : Geometry_Type::TET );
            tB.mInterpOrder      = (int)Interpolation_Order::LINEAR;
            tB.mCellConn         = aDim == 2 ? Vector< real >{ 10, 11, 12 } : Vector< real >{ 10, 11, 12, 13 };
            tB.mCellCoords       = aDim == 2 ? Vector< real >{ 0, 0, 2, 0, 0, 2 } : Vector< real >{ 0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2 };
            tB.mFacetCoords      = aDim == 2 ? Vector< real >{ 0, 0, 2, 0 } : Vector< real >{ 0, 0, 0, 2, 0, 0, 0, 2, 0 };
            tB.mFacetLocalCoords = aDim == 2 ? Vector< real >{ -.7, -.4, .3, -.4 } : Vector< real >{ -.7, -.4, -1, .3, -.4, -1, -.7, .4, -1 };
            tB.mIpVertexIds      = aDim == 2 ? Vector< real >{ 20, 21, 22, 23 } : Vector< real >{ 20, 21, 22, 23, 24, 25, 26, 27 };
            tB.mIpVertexCoords   = aDim == 2 ? Vector< real >{ 0, 0, 2, 0, 2, 2, 0, 2 } : Vector< real >{ 0, 0, 0, 2, 0, 0, 2, 2, 0, 0, 2, 0, 0, 0, 2, 2, 0, 2, 2, 2, 2, 0, 2, 2 };
            tB.mDispRows         = tB.mNumIpVerts;
            tB.mDispCols         = aDim;
            tB.mIpDisplacements.resize( tB.mDispRows * aDim, 0.0 );
            tB.mClusterCellMeasure = 1.;
            tB.mClusterSideMeasure = 2.;
            return tB;
        }

        class Lookup_Mesh : public Integration_Mesh_DataBase_IG
        {
            uint mDim;

          public:
            explicit Lookup_Mesh( uint aDim )
                    : mDim( aDim )
            {
            }
            uint             get_spatial_dim() const override { return mDim; }
            Matrix< DDRMat > get_node_coordinate( moris_index aIndex ) const override
            {
                Matrix< DDRMat > tX( mDim, 1, 0. );
                if ( aIndex > 0 )
                {
                    tX( aIndex - 1, 0 ) = 2.;
                }
                return tX;
            }
        };

        class Lookup_Cluster : public Standin_Side_Cluster
        {
          public:
            Vector< Cell const * > mMembers;
            Lookup_Cluster( uint aDim, moris_index aIp )
                    : Standin_Side_Cluster( lookup_bundle( aDim, 100, aIp ) )
            {
            }
            Vector< Cell const * > const &get_primary_cells_in_cluster( Leader_Follower = Leader_Follower::LEADER ) const override { return mMembers; }
            uint                          get_num_primary_cells() const override { return mMembers.size(); }
            Matrix< IndexMat >            get_cell_side_ordinals( Leader_Follower = Leader_Follower::LEADER ) const override { return Matrix< IndexMat >( 1, mMembers.size(), 0 ); }
            Matrix< DDRMat >              get_cell_local_coords_on_side_wrt_interp_cell( moris_index aIndex, Leader_Follower aSide = Leader_Follower::LEADER ) const override
            {
                Matrix< DDRMat > tX = Standin_Side_Cluster::get_cell_local_coords_on_side_wrt_interp_cell( 0, aSide );
                for ( uint tI = 0; tI < tX.n_rows(); ++tI )
                {
                    tX( tI, 0 ) += .13 * aIndex;
                }
                return tX;
            }
        };

        struct Lookup_Fixture
        {
            Lookup_Mesh                                       mMesh;
            Vector< std::unique_ptr< Standin_Side_Cluster > > mCells;
            Vector< std::unique_ptr< Lookup_Cluster > >       mClusters;
            Vector< std::unique_ptr< Side_Set > >             mSets;
            Vector< Side_Set const * >                        mSideSets;
            uint                                              mDim;
            explicit Lookup_Fixture( uint aDimension, uint aPerSet = 3, bool aMultipleSets = true, bool aDuplicates = true )
                    : mMesh( aDimension )
                    , mDim( aDimension )
            {
                moris_index tNext = 100;
                for ( uint tIset = 0; tIset < ( aMultipleSets ? 2u : 1u ); ++tIset )
                {
                    Vector< Cluster const * > tPointers;
                    for ( uint tIc = 0; tIc < aPerSet; ++tIc )
                    {
                        auto tCluster = std::make_unique< Lookup_Cluster >( mDim, 1000 + tIset * aPerSet + tIc );
                        for ( uint tI = 0; tI < 2; ++tI )
                        {
                            auto tCell = std::make_unique< Standin_Side_Cluster >( lookup_bundle( mDim, tNext++, 1000 + tIset * aPerSet + tIc ) );
                            tCluster->mMembers.push_back( tCell->get_primary_cells_in_cluster()( 0 ) );
                            mCells.emplace_back( std::move( tCell ) );
                        }
                        // Deliberate additional memberships; legacy lookup chooses first.
                        if ( aDuplicates && ( tIc == aPerSet - 1 || tIset == 1 ) )
                        {
                            tCluster->mMembers.push_back( mCells( 0 )->get_primary_cells_in_cluster()( 0 ) );
                        }
                        tPointers.push_back( tCluster.get() );
                        mClusters.emplace_back( std::move( tCluster ) );
                    }
                    auto tSet = std::make_unique< Side_Set >( "lookup_" + std::to_string( tIset ), tPointers, Matrix< IndexMat >{ { 0 } }, mDim );
                    mSideSets.push_back( tSet.get() );
                    mSets.emplace_back( std::move( tSet ) );
                }
            }
            void deform( Surface_Mesh &aSurface, double aPhase ) const
            {
                for ( auto const &tCluster : mClusters )
                {
                    auto const      &tIp = tCluster->get_interpolation_cell();
                    Matrix< DDRMat > tValues( tIp.get_number_of_vertices(), mDim, 0. );
                    for ( uint tN = 0; tN < tValues.n_rows(); ++tN )
                    {
                        for ( uint tD = 0; tD < mDim; ++tD )
                        {
                            tValues( tN, tD ) = .001 * tIp.get_index() + .025 * ( tN + 1 ) + .01 * tD + aPhase * ( tN + 1 );
                        }
                    }
                    aSurface.set_ip_element_displacement( tIp.get_index(), tValues );
                }
                aSurface.refresh_derived_quantities();
            }
        };

        // Unmodified coordinate-query algorithm used before the cache patch. It is an
        // independent traversal oracle, including first-match/duplicate membership rules.
        Matrix< DDRMat > legacy_coordinates( Surface_Mesh const &aSurface, Vector< Side_Set const * > const &aSets, moris_index aLocal, Matrix< DDRMat > const &aReferenceVertices )
        {
            Matrix< DDRMat > tVertices = aReferenceVertices;
            auto             tIds      = aSurface.get_vertices_of_cell( aLocal );
            Matrix< DDRMat > tResult( tVertices.n_rows(), tIds.size() );
            auto             tGlobal = aSurface.get_global_cell_index( aLocal );
            Cluster const   *tChosen = nullptr;
            for ( auto const *tSet : aSets )
            {
                for ( uint tC = 0; tC < tSet->get_num_clusters_on_set(); ++tC )
                {
                    auto *tCandidate = tSet->get_clusters_by_index( tC );
                    auto  tPrimary   = tCandidate->get_primary_cells_in_cluster( Leader_Follower::LEADER );
                    for ( auto const *tCell : tPrimary )
                    {
                        if ( tCell->get_index() == tGlobal )
                        {
                            tChosen = tCandidate;
                            break;
                        }
                    }
                    if ( tChosen )
                    {
                        break;
                    }
                }
                if ( tChosen )
                {
                    break;
                }
            }
            if ( tChosen )
            {
                moris_index tOrdinal = -1;
                for ( uint tI = 0; tI < tChosen->get_num_primary_cells(); ++tI )
                {
                    if ( tChosen->get_primary_cells_in_cluster()( tI )->get_index() == tGlobal )
                    {
                        tOrdinal = tI;
                        break;
                    }
                }
                auto             tCoordinates = tChosen->get_cell_local_coords_on_side_wrt_interp_cell( tOrdinal );
                auto const      &tIp          = tChosen->get_interpolation_cell();
                Matrix< DDRMat > tIpVertices;
                tIp.get_cell_info()->get_loc_coords_of_cell( tIpVertices );
                auto tDisplacement = aSurface.mIPElementDisplacements.find( tIp.get_index() );
                if ( tDisplacement != aSurface.mIPElementDisplacements.end() )
                {
                    Interpolation_Rule tRule( tIp.get_geometry_type(), Interpolation_Type::LAGRANGE, tIp.get_cell_info()->get_cell_interpolation_order(), Interpolation_Type::UNDEFINED, Interpolation_Order::UNDEFINED );
                    Space_Interpolator tInterpolator( tRule );
                    tInterpolator.set_space_coeff( tDisplacement->second );
                    tInterpolator.set_space_param_coeff( tIpVertices );
                    for ( uint tI = 0; tI < tIds.size(); ++tI )
                    {
                        tInterpolator.set_space( trans( tCoordinates.get_row( tI ) ) );
                        tResult.set_column( tI, tVertices.get_column( tIds( tI ) ) + trans( tInterpolator.valx() ) );
                    }
                    return tResult;
                }
            }
            for ( uint tI = 0; tI < tIds.size(); ++tI )
            {
                tResult.set_column( tI, tVertices.get_column( tIds( tI ) ) );
            }
            return tResult;
        }

        Matrix< DDRMat > reference_coordinates( Surface_Mesh const &aSurface, Lookup_Mesh const &aMesh )
        {
            Matrix< DDRMat > tVertices( aSurface.get_spatial_dimension(), aSurface.get_number_of_vertices() );
            for ( uint tI = 0; tI < aSurface.get_number_of_vertices(); ++tI )
            {
                tVertices.set_column( tI, aMesh.get_node_coordinate( aSurface.get_global_vertex_index( tI ) ) );
            }
            return tVertices;
        }

        void compare_every_cell( Surface_Mesh const &aSurface, Vector< Side_Set const * > const &aSets, Lookup_Mesh const &aMesh )
        {
            auto tVertices = reference_coordinates( aSurface, aMesh );
            for ( uint tCell = 0; tCell < aSurface.get_number_of_cells(); ++tCell )
            {
                auto tIg = aSurface.get_global_cell_index( tCell );
                REQUIRE( aSurface.has_cell( tIg ) );
                moris_index tExpectedCluster = -1;
                moris_index tExpectedOrdinal = -1;
                for ( auto const *tSet : aSets )
                {
                    for ( uint tC = 0; tC < tSet->get_num_clusters_on_set(); ++tC )
                    {
                        auto const &tPrimary = tSet->get_clusters_by_index( tC )->get_primary_cells_in_cluster();
                        for ( uint tI = 0; tI < tPrimary.size(); ++tI )
                        {
                            if ( tPrimary( tI )->get_index() == tIg )
                            {
                                tExpectedCluster = tC;
                                tExpectedOrdinal = tI;
                                break;
                            }
                        }
                        if ( tExpectedCluster >= 0 )
                        {
                            break;
                        }
                    }
                    if ( tExpectedCluster >= 0 )
                    {
                        break;
                    }
                }
                REQUIRE( aSurface.get_cluster_of_cell( tCell ) == tExpectedCluster );
                REQUIRE( aSurface.get_cluster_local_cell_index( tCell ) == tExpectedOrdinal );
                auto tExpected = legacy_coordinates( aSurface, aSets, tCell, tVertices );
                auto tActual   = aSurface.get_vertex_coordinates_of_cell( tCell );
                REQUIRE( tActual.n_rows() == tExpected.n_rows() );
                REQUIRE( tActual.n_cols() == tExpected.n_cols() );
                for ( uint tI = 0; tI < tActual.numel(); ++tI )
                {
                    REQUIRE( std::isfinite( tActual( tI ) ) );
                    REQUIRE( tActual( tI ) == tExpected( tI ) );
                }
            }
        }
    }    // namespace

    TEST_CASE( "Surface lookup preserves memberships and coordinates across deformation", "[surface_lookup]" )
    {
        for ( uint tDim : { 2u, 3u } )
        {
            for ( bool tMultiple : { false, true } )
            {
                Lookup_Fixture tFixture( tDim, 3, tMultiple, true );
                Surface_Mesh   tSurface( &tFixture.mMesh, tFixture.mSideSets );
                REQUIRE( tSurface.get_number_of_cells() == ( tMultiple ? 12 : 6 ) );
                REQUIRE_FALSE( tSurface.has_cell( -1 ) );
                REQUIRE_FALSE( tSurface.has_cell( 99999 ) );
                compare_every_cell( tSurface, tFixture.mSideSets, tFixture.mMesh );
                for ( double tPhase : { .0, .2, -.3 } )
                {
                    tFixture.deform( tSurface, tPhase );
                    compare_every_cell( tSurface, tFixture.mSideSets, tFixture.mMesh );
                    // Copying the surface for reference geometry must retain valid indices.
                    Surface_Mesh tCopy = tSurface;
                    compare_every_cell( tCopy, tFixture.mSideSets, tFixture.mMesh );
                }
                // Missing coefficients retain the undeformed-coordinate fallback.
                tSurface.mIPElementDisplacements.erase( 1000 );
                compare_every_cell( tSurface, tFixture.mSideSets, tFixture.mMesh );
            }
        }
    }

    TEST_CASE( "Surface lookup matches a newly constructed mesh after topology changes", "[surface_lookup]" )
    {
        for ( uint tCount : { 1u, 4u } )
        {
            Lookup_Fixture tFixture( 3, tCount, true, true );
            Surface_Mesh   tRebuilt( &tFixture.mMesh, tFixture.mSideSets );
            tFixture.deform( tRebuilt, .15 );
            REQUIRE( tRebuilt.get_number_of_cells() == 4 * tCount );
            compare_every_cell( tRebuilt, tFixture.mSideSets, tFixture.mMesh );
        }
    }

    TEST_CASE( "Owner cell lookup supplies the correct IP data and skips missing requests", "[surface_lookup]" )
    {
        for ( uint tDim : { 2u, 3u } )
        {
            Lookup_Fixture         tFixture( tDim, 3, true, true );
            Vector< Surface_Mesh > tSurfaces;
            for ( auto const *tSet : tFixture.mSideSets )
            {
                Vector< Side_Set const * > tSingle = { tSet };
                tSurfaces.push_back( Surface_Mesh( &tFixture.mMesh, tSingle ) );
                tFixture.deform( tSurfaces( tSurfaces.size() - 1 ), .1 );
            }
            Vector< Standin_Bundle > tRequests;
            for ( uint tMesh = 0; tMesh < tSurfaces.size(); ++tMesh )
            {
                for ( uint tCell = 0; tCell < tSurfaces( tMesh ).get_number_of_cells(); ++tCell )
                {
                    Standin_Bundle tRequest;
                    tRequest.mOwnerRank      = 0;
                    tRequest.mRequesterRank  = 0;
                    tRequest.mMeshIndex      = tMesh;
                    tRequest.mOwnerCellIndex = tSurfaces( tMesh ).get_global_cell_index( tCell );
                    tRequests.push_back( tRequest );
                }
            }
            auto tValid              = tRequests.size();
            auto tMissing            = tRequests( 0 );
            tMissing.mOwnerCellIndex = 99999;
            tRequests.push_back( tMissing );
            tMissing            = tRequests( 0 );
            tMissing.mMeshIndex = -1;
            tRequests.push_back( tMissing );
            tMissing            = tRequests( 0 );
            tMissing.mMeshIndex = 99;
            tRequests.push_back( tMissing );
            auto tBundles = Contact_Standin_Supply::build_bundles( tRequests, tFixture.mSideSets, tSurfaces );
            REQUIRE( tBundles.size() == tValid );
            for ( uint tI = 0; tI < tBundles.size(); ++tI )
            {
                auto const    &tRequest = tRequests( tI );
                auto const    &tBundle  = tBundles( tI );
                auto const    &tSurface = tSurfaces( tRequest.mMeshIndex );
                auto const    *tSet     = tFixture.mSideSets( tRequest.mMeshIndex );
                Cluster const *tChosen  = nullptr;
                moris_index    tOrdinal = -1;
                for ( uint tC = 0; tC < tSet->get_num_clusters_on_set(); ++tC )
                {
                    auto const *tCandidate = tSet->get_clusters_by_index( tC );
                    auto const &tPrimary   = tCandidate->get_primary_cells_in_cluster();
                    for ( uint tJ = 0; tJ < tPrimary.size(); ++tJ )
                    {
                        if ( tPrimary( tJ )->get_index() == tRequest.mOwnerCellIndex )
                        {
                            tChosen  = tCandidate;
                            tOrdinal = tJ;
                            break;
                        }
                    }
                    if ( tChosen )
                    {
                        break;
                    }
                }
                REQUIRE( tChosen != nullptr );
                REQUIRE( tBundle.mOwnerCellIndex == tRequest.mOwnerCellIndex );
                REQUIRE( tBundle.mIpCellIndex == tChosen->get_interpolation_cell().get_index() );
                auto tExpectedLocal = tChosen->get_cell_local_coords_on_side_wrt_interp_cell( tOrdinal );
                for ( uint tN = 0; tN < tExpectedLocal.n_rows(); ++tN )
                {
                    for ( uint tD = 0; tD < tDim; ++tD )
                    {
                        REQUIRE( tBundle.mFacetLocalCoords( tN * tDim + tD ) == tExpectedLocal( tN, tD ) );
                    }
                }
                auto                       tVertices = reference_coordinates( tSurface, tFixture.mMesh );
                Vector< Side_Set const * > tSingle   = { tSet };
                auto                       tExpected = legacy_coordinates( tSurface, tSingle, tSurface.get_local_cell_index( tRequest.mOwnerCellIndex ), tVertices );
                for ( uint tN = 0; tN < tExpected.n_cols(); ++tN )
                {
                    for ( uint tD = 0; tD < tDim; ++tD )
                    {
                        REQUIRE( tBundle.mFacetCoords( tN * tDim + tD ) == tExpected( tD, tN ) );
                    }
                }
                auto const &tDisplacement = tSurface.mIPElementDisplacements.at( tBundle.mIpCellIndex );
                for ( uint tN = 0; tN < tDisplacement.n_rows(); ++tN )
                {
                    for ( uint tD = 0; tD < tDim; ++tD )
                    {
                        REQUIRE( tBundle.mIpDisplacements( tN * tDim + tD ) == tDisplacement( tN, tD ) );
                    }
                }
            }
            Vector< Surface_Mesh > tNoSurfaces;
            REQUIRE( Contact_Standin_Supply::build_bundles( tRequests, tFixture.mSideSets, tNoSurfaces ).empty() );
        }
    }

    TEST_CASE( "Exact initial nonlinear ray intersections converge", "[contact_ray_consistency]" )
    {
        for ( uint tDim : { 2u, 3u } )
        {
            INFO( "space dimension " << tDim );
            Interpolation_Rule tRule( tDim == 2 ? Geometry_Type::QUAD : Geometry_Type::HEX,
                    Interpolation_Type::LAGRANGE,
                    Interpolation_Order::LINEAR,
                    Interpolation_Type::UNDEFINED,
                    Interpolation_Order::UNDEFINED );
            Space_Interpolator tGeometry( tRule ), tField( tRule );
            Matrix< DDRMat >   tCoordinates = tDim == 2
                                                    ? Matrix< DDRMat >{ { 0, 0 }, { 2, 0 }, { 2, 2 }, { 0, 2 } }
                                                    : Matrix< DDRMat >{ { 0, 0, 0 }, { 2, 0, 0 }, { 2, 2, 0 }, { 0, 2, 0 }, { 0, 0, 2 }, { 2, 0, 2 }, { 2, 2, 2 }, { 0, 2, 2 } };
            tGeometry.set_space_coeff( tCoordinates );
            tField.set_space_coeff( Matrix< DDRMat >( tCoordinates.n_rows(), tDim, 0.0 ) );
            Matrix< DDRMat >   tLocal = tDim == 2
                                              ? Matrix< DDRMat >{ { -1, -1 }, { 1, -1 } }
                                              : Matrix< DDRMat >{ { -1, -1, -1 }, { 1, -1, -1 }, { -1, 1, -1 } };
            Interpolation_Rule tFacetRule( tDim == 2 ? Geometry_Type::LINE : Geometry_Type::TRI,
                    Interpolation_Type::LAGRANGE,
                    Interpolation_Order::LINEAR,
                    Interpolation_Type::UNDEFINED,
                    Interpolation_Order::UNDEFINED );
            Space_Interpolator tFacet( tFacetRule );
            tFacet.set_space_param_coeff( trans( tLocal ) );
            tFacet.set_space( Matrix< DDRMat >( tDim - 1, 1, 0.0 ) );
            tGeometry.set_space( trans( tLocal ) * trans( tFacet.NXi() ) );
            Matrix< DDRMat > tOrigin = trans( tGeometry.valx() );
            Matrix< DDRMat > tDirection( tDim, 1, 0.0 );
            tDirection( tDim - 1, 0 ) = 1.0;
            Ray_Line_Intersection tRay( tDim );
            tRay.set_ray_origin( tOrigin );
            tRay.set_ray_direction( tDirection );
            tRay.perform_nonlinear_raytracing( tGeometry, tField, tOrigin, tDirection, tLocal );
            REQUIRE( tRay.has_intersection() );
            REQUIRE( std::isfinite( tRay.get_signed_ray_length() ) );
            REQUIRE( std::abs( tRay.get_signed_ray_length() ) < 1e-12 );

            Matrix< DDRMat > tOffsetOrigin = tOrigin + 0.125 * tDirection;
            tRay.set_ray_origin( tOffsetOrigin );
            tRay.perform_nonlinear_raytracing( tGeometry, tField, tOffsetOrigin, tDirection, tLocal );
            REQUIRE( tRay.has_intersection() );
            REQUIRE( std::isfinite( tRay.get_signed_ray_length() ) );
            REQUIRE( std::abs( std::abs( tRay.get_signed_ray_length() ) - 0.125 ) < 1e-12 );
        }
    }

    TEST_CASE( "Broad phase uses nonlinear source ray origins and normals", "[contact_ray_consistency]" )
    {
        for ( uint tDim : { 2u, 3u } )
        {
            INFO( "space dimension " << tDim );
            Lookup_Fixture                                   tFixture( tDim, 1, false, false );
            Surface_Mesh                                     tSurface( &tFixture.mMesh, tFixture.mSideSets );
            Vector< std::pair< moris_index, Surface_Mesh > > tTargets;
            tTargets.push_back( { 0, tSurface } );
            MappingResult tRays( 1, tDim, 1 );
            tRays.mSourceCellIndex( 0 ) = 999;
            // This is a broad-phase test: derive a guaranteed box-intersecting
            // axis-aligned ray from the actual selected side, not an assumed xy face.
            Matrix< DDRMat > const tFacet = tSurface.get_vertex_coordinates_of_cell( 0 );
            Matrix< DDRMat >       tLower( tDim, 1 );
            Matrix< DDRMat >       tUpper( tDim, 1 );
            uint                   tNormalAxis = 0;
            for ( uint tD = 0; tD < tDim; ++tD )
            {
                tLower( tD ) = tUpper( tD ) = tFacet( tD, 0 );
                for ( uint tV = 1; tV < tFacet.n_cols(); ++tV )
                {
                    tLower( tD ) = std::min( tLower( tD ), tFacet( tD, tV ) );
                    tUpper( tD ) = std::max( tUpper( tD ), tFacet( tD, tV ) );
                }
                if ( tUpper( tD ) - tLower( tD ) < tUpper( tNormalAxis ) - tLower( tNormalAxis ) )
                {
                    tNormalAxis = tD;
                }
            }
            Matrix< DDRMat > tNonlinearOrigin( tDim, 1 );
            Matrix< DDRMat > tNonlinearNormal( tDim, 1, 0.0 );
            for ( uint tD = 0; tD < tDim; ++tD )
            {
                tNonlinearOrigin( tD ) = 0.5 * ( tLower( tD ) + tUpper( tD ) );
            }
            tNonlinearOrigin( tNormalAxis ) = tUpper( tNormalAxis ) + 1.0;
            tNonlinearNormal( tNormalAxis ) = -1.0;
            uint const tTangentAxis         = ( tNormalAxis + 1 ) % tDim;
            tRays.mSourcePhysicalCoordinateNonlinear.set_column( 0, tNonlinearOrigin );
            tRays.mNormalsNonlinear.set_column( 0, tNonlinearNormal );
            Matrix< DDRMat > tLinearOrigin = tNonlinearOrigin;
            tLinearOrigin( tTangentAxis )  = tUpper( tTangentAxis ) + 100.0;
            tRays.mSourcePhysicalCoordinate.set_column( 0, tLinearOrigin );
            tRays.mNormals.set_column( 0, tNonlinearNormal );
            // The geometric-corner ray misses; the nonlinear source ray hits.
            REQUIRE_FALSE( arborx::map_rays_to_boxes( tRays, tTargets ).empty() );

            tRays.mSourcePhysicalCoordinate = tRays.mSourcePhysicalCoordinateNonlinear;
            Matrix< DDRMat > tLinearNormal( tDim, 1, 0.0 );
            tLinearNormal( tTangentAxis ) = 1.0;
            tRays.mNormals.set_column( 0, tLinearNormal );
            // A different linearized direction must not change nonlinear candidates.
            REQUIRE_FALSE( arborx::map_rays_to_boxes( tRays, tTargets ).empty() );

            tRays.mNormals = tRays.mNormalsNonlinear;
            REQUIRE_FALSE( arborx::map_rays_to_boxes( tRays, tTargets ).empty() );

            // The alternate origins/directions must genuinely miss; otherwise
            // the positive checks would not detect use of the wrong ray fields.
            tRays.mSourcePhysicalCoordinateNonlinear.set_column( 0, tLinearOrigin );
            REQUIRE( arborx::map_rays_to_boxes( tRays, tTargets ).empty() );
            tRays.mSourcePhysicalCoordinateNonlinear.set_column( 0, tNonlinearOrigin );
            tRays.mNormalsNonlinear.set_column( 0, tLinearNormal );
            REQUIRE( arborx::map_rays_to_boxes( tRays, tTargets ).empty() );
        }
    }
}    // namespace moris::mtk
#endif
