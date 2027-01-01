/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Background_Cell_Lists.cpp
 *
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <set>

#include "catch.hpp"
#include "paths.hpp"
#include "parameters.hpp"
#include "cl_Matrix.hpp"
#include "cl_Communication_Tools.hpp"

#define protected public
#define private public
#include "cl_XTK_Model.hpp"
#include "cl_XTK_Integration_Mesh_Generator.hpp"
#include "cl_XTK_Elevate_Order_Interface.hpp"
#include "cl_XTK_Node_Hierarchy_Interface.hpp"
#include "cl_XTK_Octree_Interface.hpp"
#include "cl_XTK_Regular_Subdivision_Interface.hpp"
#undef protected
#undef private

#include "cl_HMR.hpp"
#include "cl_HMR_Mesh_Interpolation.hpp"
#include "cl_GEN_Circle.hpp"
#include "cl_GEN_Plane.hpp"
#include "cl_GEN_Surface_Mesh_Geometry.hpp"

namespace moris::xtk
{
    namespace
    {
        // Background mesh, geometry and XTK model, kept alive together
        struct Test_Model
        {
            std::unique_ptr< hmr::HMR >                    mHMR;
            std::unique_ptr< hmr::Interpolation_Mesh_HMR > mMesh;
            std::unique_ptr< gen::Geometry_Engine >        mGeometryEngine;
            std::unique_ptr< Model >                       mModel;
        };

        // ----------------------------------------------------------------------------------

        // Creates a linear background mesh of the unit square or cube, before any decomposition
        Test_Model create_model(
                const Vector< uint >&                             aNumElements,
                const Vector< std::shared_ptr< gen::Geometry > >& aGeometries )
        {
            Test_Model tTest;
            const uint tDim = aNumElements.size();

            moris::Module_Parameter_Lists tHMRParameters( Module_Type::HMR );
            tHMRParameters.set( "number_of_elements_per_dimension", aNumElements );
            tHMRParameters.set( "domain_dimensions", Vector< real >( tDim, 1.0 ) );
            tHMRParameters.set( "lagrange_output_meshes", "0" );
            tHMRParameters.set( "lagrange_orders", "1" );
            tHMRParameters.set( "lagrange_pattern", "0" );
            tHMRParameters.set( "bspline_orders", "1" );
            tHMRParameters.set( "bspline_pattern", "0" );
            tHMRParameters.set( "lagrange_to_bspline", "0" );

            tTest.mHMR = std::make_unique< hmr::HMR >( tHMRParameters );
            tTest.mHMR->perform_initial_refinement();
            tTest.mHMR->finalize();
            tTest.mMesh.reset( tTest.mHMR->create_interpolation_mesh( 0 ) );

            gen::Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mGeometries = aGeometries;
            tTest.mGeometryEngine                 = std::make_unique< gen::Geometry_Engine >( tTest.mMesh.get(), tGeometryEngineParameters );

            moris::Parameter_List tXTKParameters = moris::prm::create_xtk_parameter_list();
            tXTKParameters.insert( "has_parameter_list", true );
            tXTKParameters.set( "octree_refinement_level", "1" );

            tTest.mModel                      = std::make_unique< Model >( tDim, tTest.mMesh.get(), tTest.mGeometryEngine.get() );
            tTest.mModel->mVerbose            = false;
            tTest.mModel->mParameterList      = tXTKParameters;
            tTest.mModel->mBsplineMeshIndices = { { 0 } };

            return tTest;
        }

        // ----------------------------------------------------------------------------------

        // The circle cuts the middle column of a 3 x 3 mesh
        std::shared_ptr< gen::Geometry > create_cutting_circle()
        {
            return std::make_shared< gen::Level_Set_Geometry >( std::make_shared< gen::Circle >( 3.0, 0.5, 2.5 ) );
        }

        // ----------------------------------------------------------------------------------

        // Integration cells, and vertices used by them, in one background cell
        struct Cell_Content
        {
            uint                    mNumIgCells = 0;
            real                    mMeasure    = 0.0;
            std::set< moris_index > mUsedVertices;
            std::set< moris_index > mGroupVertices;
        };

        Vector< Cell_Content > get_content( const Test_Model& aTest )
        {
            Cut_Integration_Mesh*  tCutMesh = aTest.mModel->get_cut_integration_mesh();
            Vector< Cell_Content > tContent( aTest.mMesh->get_num_elems() );

            for ( uint iCell = 0; iCell < tContent.size(); iCell++ )
            {
                for ( const mtk::Cell* iIgCell : tCutMesh->get_ig_cell_group( iCell )->mIgCellGroup )
                {
                    tContent( iCell ).mNumIgCells++;
                    tContent( iCell ).mMeasure += iIgCell->compute_cell_measure();

                    const Matrix< IndexMat > tVertices = iIgCell->get_vertex_inds();
                    tContent( iCell ).mUsedVertices.insert( tVertices.cbegin(), tVertices.cend() );
                }

                const std::shared_ptr< IG_Vertex_Group > tGroup = tCutMesh->get_vertex_group( iCell );
                for ( uint iVertex = 0; iVertex < tGroup->size(); iVertex++ )
                {
                    tContent( iCell ).mGroupVertices.insert( tGroup->get_vertex( iVertex )->get_index() );
                }
            }

            return tContent;
        }

        // ----------------------------------------------------------------------------------

#ifdef MORIS_HAVE_GEOMPACK
        // Different points must have different IDs. All processors must also use the same single ID for a point, unless
        // aAllowDuplicates is set: the post-triangulation creates its own nodes on faces shared with cut cells. Collective.
        void check_vertex_ids( const Test_Model& aTest, bool aAllowDuplicates )
        {
            Cut_Integration_Mesh* tCutMesh     = aTest.mModel->get_cut_integration_mesh();
            const uint            tNumVertices = tCutMesh->get_num_entities( mtk::EntityRank::NODE, 0 );

            // One column per vertex, with the coordinates and the ID
            Matrix< DDRMat > tVertices( 4, tNumVertices, 0.0 );
            for ( uint iVertex = 0; iVertex < tNumVertices; iVertex++ )
            {
                const Matrix< DDRMat > tCoordinates = tCutMesh->get_mtk_vertex( iVertex ).get_coords();
                for ( uint iDim = 0; iDim < tCoordinates.numel(); iDim++ )
                {
                    tVertices( iDim, iVertex ) = tCoordinates( iDim );
                }
                tVertices( 3, iVertex ) = tCutMesh->get_glb_entity_id_from_entity_loc_index( iVertex, mtk::EntityRank::NODE, 0 );
            }

            Vector< Matrix< DDRMat > > tAllVertices;
            gatherv_mats( tVertices, tAllVertices );

            // Compare on the base processor; rounding absorbs differences between the processors
            std::map< std::array< long, 3 >, long > tPointToId;
            std::map< long, std::array< long, 3 > > tIdToPoint;
            uint                                    tNumDuplicates = 0;
            uint                                    tNumReusedIds  = 0;

            for ( const Matrix< DDRMat >& iVertices : tAllVertices )
            {
                for ( uint iVertex = 0; iVertex < iVertices.n_cols(); iVertex++ )
                {
                    std::array< long, 3 > tPoint;
                    for ( uint iDim = 0; iDim < 3; iDim++ )
                    {
                        tPoint[ iDim ] = std::lround( 1e8 * iVertices( iDim, iVertex ) );
                    }
                    const long tId = std::lround( iVertices( 3, iVertex ) );

                    tNumDuplicates += tPointToId.emplace( tPoint, tId ).first->second != tId;
                    tNumReusedIds += tIdToPoint.emplace( tId, tPoint ).first->second != tPoint;
                }
            }

            CHECK( tNumReusedIds == 0 );
            CHECK( ( aAllowDuplicates or tNumDuplicates == 0 ) );
        }
#endif

        // ----------------------------------------------------------------------------------

        // Every cell is decomposed exactly once, by one of the two templates, or it is uncut
        void check_partition( const Integration_Mesh_Generation_Data& aData, uint aNumCells )
        {
            Vector< moris_index > tDecomposed = aData.mRegularSubdivisionBgCellInds;
            tDecomposed.append( aData.mDelaunayBgCellInds );
            std::sort( tDecomposed.begin(), tDecomposed.end() );

            REQUIRE( tDecomposed.size() == aData.mAllDecomposedBgCellInds.size() );
            CHECK( std::equal( tDecomposed.begin(), tDecomposed.end(), aData.mAllDecomposedBgCellInds.begin() ) );

            Vector< moris_index > tAllCells = tDecomposed;
            tAllCells.append( aData.mAllNonIntersectedBgCellInds );
            std::sort( tAllCells.begin(), tAllCells.end() );

            REQUIRE( tAllCells.size() == aNumCells );
            for ( uint iCell = 0; iCell < aNumCells; iCell++ )
            {
                CHECK( tAllCells( iCell ) == (moris_index)iCell );
            }
        }

        // ----------------------------------------------------------------------------------

        // A geometry which does not cut any edge, but which has a surface point in the center cell
        class Surface_Point_Geometry : public gen::Level_Set_Geometry
        {
          public:
            Surface_Point_Geometry()
                    : gen::Level_Set_Geometry( std::make_shared< gen::Circle >( 10.0, 0.0, 1.0 ) )
            {
            }

            bool has_surface_points( mtk::Cell* aCell ) override
            {
                return aCell->get_index() == 4;
            }

            Matrix< DDRMat > get_surface_points( mtk::Cell* aCell ) override
            {
                return this->has_surface_points( aCell ) ? Matrix< DDRMat >{ { 0.2, 0.1 } } : Matrix< DDRMat >( 0, 2 );
            }
        };
    }    // namespace

    // ----------------------------------------------------------------------------------

    // Both options must triangulate the six cells that no geometry intersects, exactly once, and
    // must leave the three cut cells as they are.
    TEST_CASE( "XTK triangulates non-intersected cells", "[XTK],[XTK_Triangulate_All]" )
    {
        if ( par_size() == 1 )
        {
            const uint tOrder          = GENERATE( 1u, 2u );
            const bool tTriangulateAll = GENERATE( false, true );
            const bool tInPost         = GENERATE( false, true );
            CAPTURE( tOrder, tTriangulateAll, tInPost );

            auto tDecompose = [ & ]( bool aTriangulateAll, bool aInPost ) {
                Test_Model tTest                    = create_model( { 3, 3 }, { create_cutting_circle() } );
                tTest.mModel->mIgElementOrder       = tOrder;
                tTest.mModel->mTriangulateAll       = aTriangulateAll;
                tTest.mModel->mTriangulateAllInPost = aInPost;
                tTest.mModel->decompose( { Subdivision_Method::NC_REGULAR_SUBDIVISION_QUAD4, Subdivision_Method::C_TRI3 } );

                return get_content( tTest );
            };

            const Vector< Cell_Content > tReference = tDecompose( false, false );
            const Vector< Cell_Content > tContent   = tDecompose( tTriangulateAll, tInPost );

            // Without either option, uncut cells are not decomposed
            const bool tDecomposeUncut = tTriangulateAll or tInPost;
            uint       tNumUncutCells  = 0;

            for ( uint iCell = 0; iCell < tContent.size(); iCell++ )
            {
                CAPTURE( iCell );

                if ( tReference( iCell ).mNumIgCells > 4 )
                {
                    CHECK( tContent( iCell ).mNumIgCells == tReference( iCell ).mNumIgCells );
                    CHECK( tContent( iCell ).mUsedVertices.size() == tReference( iCell ).mUsedVertices.size() );
                }
                else
                {
                    tNumUncutCells++;
                    if ( tDecomposeUncut )
                    {
                        // Four triangles, with one center node and eight midside nodes for the second order
                        CHECK( tContent( iCell ).mNumIgCells == 4 );
                        CHECK( tContent( iCell ).mUsedVertices.size() == ( tOrder == 1 ? 5 : 13 ) );
                    }
                }

                // Vertices of a cell must be in its group, as other parts of XTK look them up there
                CHECK( std::includes(
                        tContent( iCell ).mGroupVertices.begin(),
                        tContent( iCell ).mGroupVertices.end(),
                        tContent( iCell ).mUsedVertices.begin(),
                        tContent( iCell ).mUsedVertices.end() ) );
            }

            CHECK( tNumUncutCells == 6 );
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK background cell lists", "[XTK],[XTK_Cell_Lists]" )
    {
        if ( par_size() == 1 )
        {
            const bool tTriangulateAll = GENERATE( false, true );
            CAPTURE( tTriangulateAll );

            const Vector< enum Subdivision_Method > tMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_QUAD4, Subdivision_Method::C_TRI3 };

            SECTION( "cut and uncut cells" )
            {
                Test_Model tTest              = create_model( { 3, 3 }, { create_cutting_circle() } );
                tTest.mModel->mTriangulateAll = tTriangulateAll;
                tTest.mModel->decompose( tMethods );
                Cut_Integration_Mesh* tCutMesh = tTest.mModel->get_cut_integration_mesh();

                Integration_Mesh_Generator       tGenerator( tTest.mModel.get(), tMethods );
                Integration_Mesh_Generation_Data tData;
                tGenerator.determine_intersected_background_cells( tData, tCutMesh, tTest.mMesh.get() );
                tGenerator.determine_non_intersected_background_cells( tData, tCutMesh, tTest.mMesh.get() );

                check_partition( tData, 9 );
                CHECK( tData.mAllNonIntersectedBgCellInds.size() == ( tTriangulateAll ? 0 : 6 ) );
            }

            SECTION( "cell with a surface point but without cut edges" )
            {
                // Without GEOMPACK, XTK cannot decompose this mesh, so take the cut mesh from another one
                Test_Model tTest              = create_model( { 3, 3 }, { std::make_shared< Surface_Point_Geometry >() } );
                Test_Model tCutTest           = create_model( { 3, 3 }, { create_cutting_circle() } );
                tTest.mModel->mTriangulateAll = tTriangulateAll;
                tCutTest.mModel->decompose( tMethods );
                Cut_Integration_Mesh* tCutMesh = tCutTest.mModel->get_cut_integration_mesh();

                Integration_Mesh_Generator       tGenerator( tTest.mModel.get(), tMethods );
                Integration_Mesh_Generation_Data tData;
#ifdef MORIS_HAVE_GEOMPACK
                tGenerator.determine_intersected_background_cells( tData, tCutMesh, tTest.mMesh.get() );
                tGenerator.determine_non_intersected_background_cells( tData, tCutMesh, tTest.mMesh.get() );

                check_partition( tData, 9 );
                REQUIRE( tData.mDelaunayBgCellInds.size() == 1 );
                CHECK( tData.mDelaunayBgCellInds( 0 ) == 4 );
                CHECK( tData.mAllNonIntersectedBgCellInds.size() == ( tTriangulateAll ? 0 : 8 ) );
#else
                // Surface points need the Delaunay triangulation; ignoring them would leave the cell untriangulated
                CHECK_THROWS( tGenerator.determine_intersected_background_cells( tData, tCutMesh, tTest.mMesh.get() ) );
#endif
            }
        }
    }

    // ----------------------------------------------------------------------------------

    // New vertices belong to every decomposed cell, including those of the Delaunay triangulation.
    TEST_CASE( "XTK decomposition algorithms return all decomposed cells", "[XTK],[XTK_Decomposed_Cells]" )
    {
        Integration_Mesh_Generation_Data tData;
        tData.mAllDecomposedBgCellInds      = { 1, 4, 7 };
        tData.mRegularSubdivisionBgCellInds = { 1, 7 };
        tData.mDelaunayBgCellInds           = { 4 };

        moris::Parameter_List tParameters = moris::prm::create_xtk_parameter_list();

        Elevate_Order_Interface tElevateOrder( tParameters, Subdivision_Method::P_ELEVATE_ORDER_TRI3_TRI6 );
        tElevateOrder.mMeshGenerationData = &tData;
        CHECK( tElevateOrder.get_decomposed_cell_indices().size() == 3 );

        Node_Hierarchy_Interface tNodeHierarchy( tParameters );
        tNodeHierarchy.mMeshGenerationData = &tData;
        CHECK( tNodeHierarchy.get_decomposed_cell_indices().size() == 3 );

        Octree_Interface tOctree( tParameters );
        tOctree.mIgMeshGenData = &tData;
        CHECK( tOctree.get_decomposed_cell_indices().size() == 3 );

        // The regular subdivision also creates the face nodes of Delaunay cells
        Regular_Subdivision_Interface tRegular( tParameters, mtk::CellTopology::QUAD4 );
        tRegular.mMeshGenerationData = &tData;
        CHECK( tRegular.get_decomposed_cell_indices().size() == 3 );
    }

    // ----------------------------------------------------------------------------------

    // Only the last of three cells is cut, so its index differs from its position in the list.
    TEST_CASE( "XTK octree refines the cut cells", "[XTK],[XTK_Octree]" )
    {
        if ( par_size() == 1 )
        {
            auto       tPlane = std::make_shared< gen::Level_Set_Geometry >( std::make_shared< gen::Plane >( 0.9, 0.0, 0.0, 1.0, 0.0, 0.0 ) );
            Test_Model tTest  = create_model( { 3, 1, 1 }, { tPlane } );
            tTest.mModel->decompose( { Subdivision_Method::NC_OCTREE } );

            const Vector< Cell_Content > tContent = get_content( tTest );
            CHECK( tContent( 0 ).mNumIgCells <= 1 );
            CHECK( tContent( 1 ).mNumIgCells <= 1 );
            CHECK( tContent( 2 ).mNumIgCells == 8 );
            CHECK( tContent( 2 ).mMeasure == Approx( 1.0 / 3.0 ) );
        }
    }

    // ----------------------------------------------------------------------------------

#ifdef MORIS_HAVE_GEOMPACK
    // The tetrahedron has vertices inside background cells. Each background cell must be filled
    // exactly once by Delaunay, regular or post-triangulation. With two processors, cells next to the
    // processor boundary exist on both, with different indices, and must get the same vertex IDs.
    TEST_CASE( "XTK triangulates Delaunay and non-intersected cells", "[XTK],[XTK_Triangulate_All],[XTK_Delaunay]" )
    {
        if ( par_size() <= 2 )
        {
            const uint tOrder  = GENERATE( 1u, 2u );
            const bool tInPost = GENERATE( false, true );
            CAPTURE( tOrder, tInPost );

            // The post-triangulation numbers the integration cells a second time, which only works in serial
            if ( tInPost and par_size() > 1 )
            {
                return;
            }

            // Scale the tetrahedron, which spans about [ 1, 2.5 ] x [ 1, 2.5 ] x [ -0.5, 1.1 ], into the unit cube
            Submodule_Parameter_Lists tGeometryParameters( "GEOMETRIES" );
            tGeometryParameters.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tGeometryParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/test/data/tetra.obj" );
            tGeometryParameters.set( "scale", 0.3, 0.3, 0.3 );
            tGeometryParameters.set( "offset", 0.13, 0.12, 0.43 );
            tGeometryParameters.set( "intersection_tolerance", 1e-9 );
            tGeometryParameters.set( "delaunay", true );

            Vector< gen::ADV > tADVs;
            gen::ADV_Manager   tADVManager;
            gen::Node_Manager  tNodeManager( nullptr );
            auto               tTetrahedron = std::make_shared< gen::Surface_Mesh_Geometry >(
                    gen::Surface_Mesh_Parameters( tGeometryParameters( 0 ) ), tNodeManager, tADVs, tADVManager, nullptr );

            Test_Model tTest                    = create_model( { 4, 4, 4 }, { tTetrahedron } );
            tTest.mModel->mIgElementOrder       = tOrder;
            tTest.mModel->mTriangulateAll       = not tInPost;
            tTest.mModel->mTriangulateAllInPost = tInPost;
            tTest.mModel->decompose( { Subdivision_Method::NC_REGULAR_SUBDIVISION_HEX8, Subdivision_Method::C_DELAUNAY_HEX8, Subdivision_Method::C_HIERARCHY_TET4 } );

            uint tNumDelaunayCells = 0;
            for ( uint iCell = 0; iCell < tTest.mMesh->get_num_elems(); iCell++ )
            {
                tNumDelaunayCells += tTetrahedron->has_surface_points( &tTest.mMesh->get_mtk_cell( iCell ) );
            }
            CHECK( sum_all( tNumDelaunayCells ) > 0 );

            check_vertex_ids( tTest, tInPost );

            const Vector< Cell_Content > tContent = get_content( tTest );
            for ( uint iCell = 0; iCell < tContent.size(); iCell++ )
            {
                CAPTURE( iCell );
                CHECK( tContent( iCell ).mMeasure == Approx( 1.0 / 64.0 ) );
                CHECK( std::includes(
                        tContent( iCell ).mGroupVertices.begin(),
                        tContent( iCell ).mGroupVertices.end(),
                        tContent( iCell ).mUsedVertices.begin(),
                        tContent( iCell ).mUsedVertices.end() ) );
            }
        }
    }
#endif
}    // namespace moris::xtk
