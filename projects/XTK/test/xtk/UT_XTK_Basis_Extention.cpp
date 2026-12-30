/*
 * Copyright (c) 2022 University of Colorado
 *Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Unenrichment.cpp
 *
 */

#include "catch.hpp"
#include "paths.hpp"
#include "cl_Matrix.hpp"

// implementations to test
#include "cl_MTK_Mesh_Factory.hpp"

#define protected public
#define private public
#include "cl_XTK_Model.hpp"
#include "cl_XTK_Enriched_Interpolation_Mesh.hpp"
#include "cl_XTK_Integration_Mesh_Generator.hpp"
#include "cl_XTK_Elevate_Order_Interface.hpp"
#include "cl_XTK_Octree_Interface.hpp"
#undef protected
#undef private

#include "cl_XTK_Enriched_Integration_Mesh.hpp"

#include "cl_HMR_Mesh_Interpolation.hpp"
#include "cl_HMR.hpp"
#include "cl_GEN_Circle.hpp"
#include "cl_GEN_Sphere.hpp"
#include "cl_GEN_Plane.hpp"
#include "fn_PRM_HMR_Parameters.hpp"
#include "fn_PRM_XTK_Parameters.hpp"
#include "cl_MTK_Intersection_Detect.hpp"
#include "cl_MTK_Writer_Exodus.hpp"
#include "cl_XTK_Basis_Processor.hpp"
#include "fn_equal_to.hpp"

namespace moris::xtk
{
    TEST_CASE( "XTK Basis Extension", "[XTK],[XTK_Basis_Extension]" )
    {
        // This test is designed to test the XTK basis extention for a simple problem, the mesh is ouput to an exodus file
        // This is done by comparing the t-matrices at a given lagrange node before and after the extention
        if ( par_size() == 1 )
        {
            uint tLagrangeMeshIndex = 0;

            // HMR parameter list
            moris::Module_Parameter_Lists tParameters( Module_Type::HMR );

            tParameters.set( "number_of_elements_per_dimension", 3, 3 );
            tParameters.set( "domain_dimensions", 1.0, 1.0 );
            tParameters.set( "lagrange_output_meshes", "0" );

            tParameters.set( "lagrange_orders", "2" );
            tParameters.set( "lagrange_pattern", "0" );
            tParameters.set( "bspline_orders", "2" );
            tParameters.set( "bspline_pattern", "0" );

            tParameters.set( "lagrange_to_bspline", "0" );

            tParameters.set( "refinement_buffer", 1 );
            tParameters.set( "staircase_buffer", 1 );

            // create the hmr mesh
            hmr::HMR tHMR( tParameters );

            tHMR.perform_initial_refinement();

            tHMR.finalize();

            moris::hmr::Interpolation_Mesh_HMR* tInterpolationMesh = tHMR.create_interpolation_mesh( tLagrangeMeshIndex );

            // define the sphere such that it is non interacting
            auto                                              tCircle   = std::make_shared< moris::gen::Circle >( 3.0, 0.5, 2.5 );
            Vector< std::shared_ptr< moris::gen::Geometry > > tGeometry = { std::make_shared< gen::Level_Set_Geometry >( tCircle ) };

            // define ge engine
            moris::gen::Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mGeometries = tGeometry;
            moris::gen::Geometry_Engine tGeometryEngine( tInterpolationMesh, tGeometryEngineParameters );

            // xtk parameter list
            moris::Parameter_List tXTKParameters = moris::prm::create_xtk_parameter_list();
            tXTKParameters.insert( "has_parameter_list", true );
            tXTKParameters.set( "decompose", true );
            tXTKParameters.set( "decomposition_type", "conformal" );
            tXTKParameters.set( "enrich", true );
            tXTKParameters.set( "basis_rank", "bspline" );
            tXTKParameters.set( "enrich_mesh_indices", "0" );
            tXTKParameters.set( "ghost_stab", true );
            tXTKParameters.set( "multigrid", false );
            tXTKParameters.set( "verbose", true );
            tXTKParameters.set( "print_enriched_ig_mesh", false );
            tXTKParameters.set( "exodus_output_XTK_ig_mesh", false );
            tXTKParameters.set( "high_to_low_dbl_side_sets", true );
            tXTKParameters.set( "use_SPG_based_enrichment", true );

            // dimension of the
            size_t tModelDimension = 2;

            // These are necessary set function since there is a disconnect between the functions in the xtk model
            Model tXTKModel( tModelDimension, tInterpolationMesh, &tGeometryEngine );
            tXTKModel.mVerbose            = false;
            tXTKModel.mParameterList      = tXTKParameters;
            tXTKModel.mBsplineMeshIndices = { { 0 } };

            // Specify decomposition Method and Cut Mesh --- ------------------------------------
            Vector< enum Subdivision_Method > tDecompositionMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_QUAD4, Subdivision_Method::C_TRI3 };
            tXTKModel.decompose( tDecompositionMethods );

            // perform basis enrichment
            tXTKModel.perform_basis_enrichment( mtk::EntityRank::BSPLINE, 0, false, true );

            Enriched_Interpolation_Mesh& tEnrichedIPMesh = tXTKModel.get_enriched_interp_mesh( 0 );

            Matrix< IndexMat >      tBasisIndicesBeforeExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_indices();
            const Matrix< DDRMat >* tBasisWeightsBeforeExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_weights();

            Matrix< DDRMat >   tExpectedWeights = { { 0.25, 0.25, 0.25 } };
            Matrix< IndexMat > tExpectedIndices = { { 5, 3, 13, 11 } };

            // define a generic lambda function to check if two values are equal within a threshold ( works for moris_index and real types)
            auto isEqualLambda = []( const auto& a, const auto& b ) {
                moris::real const & tErrorFactor = 1.0;
                return moris::equal_to( a, b, tErrorFactor );
            };

            CHECK( std::equal( tExpectedWeights.begin(), tExpectedWeights.end(), tBasisWeightsBeforeExtension->begin(), isEqualLambda ) );
            CHECK( std::equal( tExpectedIndices.begin(), tExpectedIndices.end(), tBasisIndicesBeforeExtension.begin(), isEqualLambda ) );

            // create basis processor object
            Basis_Processor tBasisProcessor( &tXTKModel );
            tBasisProcessor.perform_basis_extention();

            // get the t-matrix info after extention
            Matrix< IndexMat >      tBasisIndicesAfterExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_indices();
            const Matrix< DDRMat >* tBasisWeightsAfterExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_weights();

            // update the expected values after extention ( they are transposed )
            tExpectedWeights = { { 0.25, 1, -0.75, 1, 0.25, -0.75 } };
            tExpectedIndices = { { 0, 3, 1, 11, 8, 9 } };

            CHECK( std::equal( tExpectedWeights.begin(), tExpectedWeights.end(), tBasisWeightsAfterExtension->begin(), isEqualLambda ) );
            CHECK( std::equal( tExpectedIndices.begin(), tExpectedIndices.end(), tBasisIndicesAfterExtension.begin(), isEqualLambda ) );

        }    // end if: serial test run

    }        // end TEST_CASE: "XTK Basis Extension"

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK Cell Agglomeration", "[XTK],[XTK_Cell_Agglomeration]" )
    {
        // This test is designed to test the XTK cell agglomeration for a simple problem, the mesh is ouput to an exodus file
        // This is done by comparing the t-matrices at a given lagrange node before and after the agglomeration
        if ( par_size() == 1 )
        {
            uint tLagrangeMeshIndex = 0;

            // HMR parameter list
            moris::Module_Parameter_Lists tParameters( Module_Type::HMR );

            tParameters.set( "number_of_elements_per_dimension", 3, 3 );
            tParameters.set( "domain_dimensions", 1.0, 1.0 );
            tParameters.set( "lagrange_output_meshes", "0" );

            tParameters.set( "lagrange_orders", "1" );
            tParameters.set( "lagrange_pattern", "0" );
            tParameters.set( "bspline_orders", "1" );
            tParameters.set( "bspline_pattern", "0" );

            tParameters.set( "lagrange_to_bspline", "0" );

            tParameters.set( "refinement_buffer", 1 );
            tParameters.set( "staircase_buffer", 1 );

            // create the hmr mesh
            hmr::HMR tHMR( tParameters );

            tHMR.perform_initial_refinement();

            tHMR.finalize();

            moris::hmr::Interpolation_Mesh_HMR* tInterpolationMesh = tHMR.create_interpolation_mesh( tLagrangeMeshIndex );

            // define the sphere such that it is non interacting
            auto                                              tCircle   = std::make_shared< moris::gen::Circle >( 3.0, 0.5, 2.5 );
            Vector< std::shared_ptr< moris::gen::Geometry > > tGeometry = { std::make_shared< gen::Level_Set_Geometry >( tCircle ) };

            // define ge engine
            moris::gen::Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mGeometries = tGeometry;
            moris::gen::Geometry_Engine tGeometryEngine( tInterpolationMesh, tGeometryEngineParameters );

            // xtk parameter list
            moris::Parameter_List tXTKParameters = moris::prm::create_xtk_parameter_list();
            tXTKParameters.insert( "has_parameter_list", true );
            tXTKParameters.set( "decompose", true );
            tXTKParameters.set( "decomposition_type", "conformal" );
            tXTKParameters.set( "enrich", true );
            tXTKParameters.set( "basis_rank", "bspline" );
            tXTKParameters.set( "enrich_mesh_indices", "0" );
            tXTKParameters.set( "ghost_stab", true );
            tXTKParameters.set( "multigrid", false );
            tXTKParameters.set( "verbose", true );
            tXTKParameters.set( "print_enriched_ig_mesh", false );
            tXTKParameters.set( "exodus_output_XTK_ig_mesh", false );
            tXTKParameters.set( "high_to_low_dbl_side_sets", true );
            tXTKParameters.set( "use_SPG_based_enrichment", true );

            // dimension of the
            size_t tModelDimension = 2;

            // These are necessary set function since there is a disconnect between the functions in the xtk model
            Model tXTKModel( tModelDimension, tInterpolationMesh, &tGeometryEngine );
            tXTKModel.mVerbose            = false;
            tXTKModel.mParameterList      = tXTKParameters;
            tXTKModel.mBsplineMeshIndices = { { 0 } };

            // Specify decomposition Method and Cut Mesh --- ------------------------------------
            Vector< enum Subdivision_Method > tDecompositionMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_QUAD4, Subdivision_Method::C_TRI3 };
            tXTKModel.decompose( tDecompositionMethods );

            // perform basis enrichment based on the SPGs
            tXTKModel.perform_basis_enrichment( mtk::EntityRank::BSPLINE, 0, false, true );

            // get the enriched interpolation mesh
            Enriched_Interpolation_Mesh& tEnrichedIPMesh = tXTKModel.get_enriched_interp_mesh( 0 );

            // get t-matrices before extention
            Matrix< IndexMat >      tBasisIndicesBeforeExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_indices();
            const Matrix< DDRMat >* tBasisWeightsBeforeExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_weights();

            // initialize the expected values fore the t-matrices
            Matrix< DDRMat >   tExpectedWeights = { { 1.0 } };
            Matrix< IndexMat > tExpectedIndices = { { 8 } };

            // define a generic lambda function to check if two values are equal within a threshold ( works for moris_index and real types)
            auto isEqualLambda = []( const auto& aA, const auto& aB ) {
                moris::real const & tErrorFactor = 1.0;
                return moris::equal_to( aA, aB, tErrorFactor );
            };

            // check if the t-matrices are correct before extention
            CHECK( std::equal( tExpectedWeights.begin(), tExpectedWeights.end(), tBasisWeightsBeforeExtension->begin(), isEqualLambda ) );
            CHECK( std::equal( tExpectedIndices.begin(), tExpectedIndices.end(), tBasisIndicesBeforeExtension.begin(), isEqualLambda ) );

            // create basis processor object and perform cell agglomeration
            Basis_Processor tBasisProcessor( &tXTKModel );
            tBasisProcessor.perform_cell_agglomeration();

            // get the t-matrix info after extention
            Matrix< IndexMat >      tBasisIndicesAfterExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_indices();
            const Matrix< DDRMat >* tBasisWeightsAfterExtension = tEnrichedIPMesh.get_mtk_vertex( 9 ).get_interpolation( 0 )->get_weights();

            // update the expected values after extention ( they are transposed )
            tExpectedWeights = { { 2.0, -1.0 } };
            tExpectedIndices = { { 10, 11 } };

            // check if the t-matrices are correct after extention
            CHECK( std::equal( tExpectedWeights.begin(), tExpectedWeights.end(), tBasisWeightsAfterExtension->begin(), isEqualLambda ) );
            CHECK( std::equal( tExpectedIndices.begin(), tExpectedIndices.end(), tBasisIndicesAfterExtension.begin(), isEqualLambda ) );

        }    // end if: serial test run

    }        // end TEST_CASE: "XTK Cell Agglomeration"

    // ----------------------------------------------------------------------------------

    // The circle cuts the middle column of a 3 x 3 mesh. Both options must also
    // triangulate the six cells that no geometry intersects.
    TEST_CASE( "XTK triangulates non-intersected cells", "[XTK],[XTK_Triangulate_All]" )
    {
        if ( par_size() == 1 )
        {
            const bool tInPost = GENERATE( false, true );

            moris::Module_Parameter_Lists tParameters( Module_Type::HMR );
            tParameters.set( "number_of_elements_per_dimension", 3, 3 );
            tParameters.set( "domain_dimensions", 1.0, 1.0 );
            tParameters.set( "lagrange_output_meshes", "0" );
            tParameters.set( "lagrange_orders", "1" );
            tParameters.set( "lagrange_pattern", "0" );
            tParameters.set( "bspline_orders", "1" );
            tParameters.set( "bspline_pattern", "0" );
            tParameters.set( "lagrange_to_bspline", "0" );

            hmr::HMR tHMR( tParameters );
            tHMR.perform_initial_refinement();
            tHMR.finalize();
            hmr::Interpolation_Mesh_HMR* tInterpolationMesh = tHMR.create_interpolation_mesh( 0 );

            auto                                   tCircle = std::make_shared< moris::gen::Circle >( 3.0, 0.5, 2.5 );
            moris::gen::Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mGeometries = { std::make_shared< gen::Level_Set_Geometry >( tCircle ) };
            moris::gen::Geometry_Engine tGeometryEngine( tInterpolationMesh, tGeometryEngineParameters );

            moris::Parameter_List tXTKParameters = moris::prm::create_xtk_parameter_list();
            tXTKParameters.insert( "has_parameter_list", true );

            Model tXTKModel( 2, tInterpolationMesh, &tGeometryEngine );
            tXTKModel.mVerbose              = false;
            tXTKModel.mParameterList        = tXTKParameters;
            tXTKModel.mBsplineMeshIndices   = { { 0 } };
            tXTKModel.mTriangulateAll       = !tInPost;
            tXTKModel.mTriangulateAllInPost = tInPost;

            Vector< enum Subdivision_Method > tDecompositionMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_QUAD4, Subdivision_Method::C_TRI3 };
            tXTKModel.decompose( tDecompositionMethods );

            // The regular subdivision splits each uncut quad into four triangles.
            Cut_Integration_Mesh* tCutMesh       = tXTKModel.get_cut_integration_mesh();
            uint                  tNumUncutCells = 0;
            for ( uint iCell = 0; iCell < tInterpolationMesh->get_num_elems(); iCell++ )
            {
                const uint tNumIgCells = tCutMesh->get_ig_cell_group( tCutMesh->get_parent_cell_group_index( iCell ) )->mIgCellGroup.size();
                INFO( "background cell " << iCell << ", in post " << tInPost );
                CHECK( tNumIgCells >= 4 );
                tNumUncutCells += tNumIgCells == 4 ? 1 : 0;
            }
            CHECK( tNumUncutCells == 6 );

            delete tInterpolationMesh;
        }
    }

    // ----------------------------------------------------------------------------------

    // New vertices belong to every decomposed cell, including those of the Delaunay triangulation.
    TEST_CASE( "XTK decomposition algorithms return all intersected cells", "[XTK],[XTK_Decomposed_Cells]" )
    {
        Integration_Mesh_Generation_Data tData;
        tData.mAllIntersectedBgCellInds     = { 1, 4, 7 };
        tData.mRegularSubdivisionBgCellInds = { 1, 7 };
        tData.mDelaunayBgCellInds           = { 4 };

        moris::Parameter_List tParameters = moris::prm::create_xtk_parameter_list();

        Elevate_Order_Interface tElevateOrder( tParameters, Subdivision_Method::P_ELEVATE_ORDER_TRI3_TRI6 );
        tElevateOrder.mMeshGenerationData = &tData;
        CHECK( tElevateOrder.get_decomposed_cell_indices().size() == 3 );

        Octree_Interface tOctree( tParameters );
        tOctree.mIgMeshGenData = &tData;
        CHECK( tOctree.get_decomposed_cell_indices().size() == 3 );
    }

    // ----------------------------------------------------------------------------------

    // A geometry which does not cut any edge, but which may have a surface point in one cell
    class Surface_Point_Geometry : public gen::Level_Set_Geometry
    {
      public:
        moris_index mCellWithPoint = MORIS_INDEX_MAX;

        Surface_Point_Geometry()
                : gen::Level_Set_Geometry( std::make_shared< moris::gen::Circle >( 10.0, 0.0, 1.0 ) )
        {
        }

        bool has_surface_points( mtk::Cell* aCell ) override
        {
            return aCell->get_index() == mCellWithPoint;
        }

        Matrix< DDRMat > get_surface_points( mtk::Cell* aCell ) override
        {
            return this->has_surface_points( aCell ) ? Matrix< DDRMat >{ { 0.2, 0.1 } } : Matrix< DDRMat >( 0, 2 );
        }
    };

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK cells with surface points", "[XTK],[XTK_Surface_Points]" )
    {
        if ( par_size() == 1 )
        {
            moris::Module_Parameter_Lists tParameters( Module_Type::HMR );
            tParameters.set( "number_of_elements_per_dimension", 3, 3 );
            tParameters.set( "domain_dimensions", 1.0, 1.0 );
            tParameters.set( "lagrange_output_meshes", "0" );
            tParameters.set( "lagrange_orders", "1" );
            tParameters.set( "lagrange_pattern", "0" );
            tParameters.set( "bspline_orders", "1" );
            tParameters.set( "bspline_pattern", "0" );
            tParameters.set( "lagrange_to_bspline", "0" );

            hmr::HMR tHMR( tParameters );
            tHMR.perform_initial_refinement();
            tHMR.finalize();
            std::unique_ptr< hmr::Interpolation_Mesh_HMR > tInterpolationMesh( tHMR.create_interpolation_mesh( 0 ) );

            auto                                   tGeometry = std::make_shared< Surface_Point_Geometry >();
            moris::gen::Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mGeometries = { tGeometry };
            moris::gen::Geometry_Engine tGeometryEngine( tInterpolationMesh.get(), tGeometryEngineParameters );

            moris::Parameter_List tXTKParameters = moris::prm::create_xtk_parameter_list();
            tXTKParameters.insert( "has_parameter_list", true );

            Model tXTKModel( 2, tInterpolationMesh.get(), &tGeometryEngine );
            tXTKModel.mVerbose            = false;
            tXTKModel.mParameterList      = tXTKParameters;
            tXTKModel.mBsplineMeshIndices = { { 0 } };

            const Vector< enum Subdivision_Method > tMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_QUAD4, Subdivision_Method::C_TRI3 };
            tXTKModel.decompose( tMethods );
            Cut_Integration_Mesh* tCutMesh = tXTKModel.get_cut_integration_mesh();

            // Without surface points, no cell is intersected
            Integration_Mesh_Generator       tGenerator( &tXTKModel, tMethods );
            Integration_Mesh_Generation_Data tUncutData;
            tGenerator.determine_non_intersected_background_cells( tUncutData, tCutMesh, tInterpolationMesh.get() );
            CHECK( tUncutData.mAllNonIntersectedBgCellInds.size() == 9 );

            // The cell with a surface point is decomposed already and must not be decomposed again
            tGeometry->mCellWithPoint = 4;
            Integration_Mesh_Generation_Data tData;
            tGenerator.determine_non_intersected_background_cells( tData, tCutMesh, tInterpolationMesh.get() );
            CHECK( tData.mAllNonIntersectedBgCellInds.size() == 8 );
            for ( moris_index iCell : tData.mAllNonIntersectedBgCellInds )
            {
                CHECK( iCell != 4 );
            }

            Integration_Mesh_Generation_Data tIntersectedData;
#ifdef MORIS_HAVE_GEOMPACK
            tGenerator.determine_intersected_background_cells( tIntersectedData, tCutMesh, tInterpolationMesh.get() );
            CHECK( tIntersectedData.mDelaunayBgCellInds.size() == 1 );
#else
            // Surface points need the Delaunay triangulation; ignoring them would leave the cell untriangulated
            CHECK_THROWS( tGenerator.determine_intersected_background_cells( tIntersectedData, tCutMesh, tInterpolationMesh.get() ) );
#endif
        }
    }
}    // namespace moris::xtk
