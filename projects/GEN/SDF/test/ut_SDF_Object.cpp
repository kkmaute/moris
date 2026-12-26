/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_SDF_Object.cpp
 *
 */

#include <catch.hpp>
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "paths.hpp"

#include "linalg_typedefs.hpp"
#include "op_minus.hpp"
#include "fn_norm.hpp"
#include "fn_dot.hpp"
#include "fn_all_true.hpp"

#include "cl_SDF_Facet_Vertex.hpp"
#include "cl_SDF_Line.hpp"
#include "cl_SDF_Object.hpp"

namespace moris::sdf
{
    TEST_CASE( "SDF::Object()", "[gen], [sdf], [object transformation test]" )
    {
        real tEpsilon = 1e-9;

        // create a 2D object
        std::string tObjectPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj";
        Object      tObject( tObjectPath );

        // expected results
        // Matrix< DDRMat > tRotationCoordsExpected = { { 0.3535533906, 0.3535533906 }, { -0.3535533906, 0.3535533906 } };
        Matrix< DDRMat > tResetCoordsExpected = { { 0.5, 0.0 }, { 0.0, 0.5 } };
        Matrix< DDRMat > tShiftCoordsExpected = { { -0.25, -0.5 }, { 0.75, 0.0 } };
        // Matrix< DDRMat > tScaleCoordsExpected    = { { -1.0, 0.0 }, { 0.0, -0.25 } };

        // reset and get first facet coordinates
        tObject.reset_coordinates();
        Matrix< DDRMat > tFacetCoords = tObject.get_all_vertex_coordinates_of_facet( 0 );

        // check reset
        CHECK( all_true( abs( tFacetCoords - tResetCoordsExpected ) < tEpsilon ) );

        // shift the object and get the second facet
        Matrix< DDRMat > tShift = { { -0.25 }, { 0.25 } };
        tObject.set_vertex_displacement( 1, tShift );
        tFacetCoords = tObject.get_all_vertex_coordinates_of_facet( 1 );

        // check shift
        CHECK( all_true( abs( tFacetCoords - tShiftCoordsExpected ) < tEpsilon ) );

        // reset and get first facet coordinates
        tObject.reset_coordinates();
        tFacetCoords = tObject.get_all_vertex_coordinates_of_facet( 0 );

        // check reset
        CHECK( all_true( abs( tFacetCoords - tResetCoordsExpected ) < tEpsilon ) );
    }
    //-------------------------------------------------------------------------------

    // ASCII STL is always three-dimensional. Constructor transforms must affect
    // every facet and remain the baseline restored by reset_coordinates().
    TEST_CASE( "SDF STL initializes dimension and constructor transforms", "[sdf][sdf-loader-regression]" )
    {
        const std::string tPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/unit_box.stl";
        Object            tOriginal( tPath );
        Object            tTransformed( tPath, 1e-8, { 10.0, 20.0, 30.0 }, { 2.0, 3.0, 4.0 } );
        REQUIRE( tOriginal.get_spatial_dimension() == 3 );
        REQUIRE( tTransformed.get_spatial_dimension() == 3 );
        REQUIRE( tOriginal.get_number_of_facets() == 12 );
        REQUIRE( tTransformed.get_number_of_facets() == tOriginal.get_number_of_facets() );

        // The transformed unit cube occupies [10,12] x [20,23] x [30,34].
        Matrix< DDRMat > tInside  = { { 10.4 }, { 20.9 }, { 31.6 } };
        Matrix< DDRMat > tOutside = { { 13.0 }, { 20.9 }, { 31.6 } };
        CHECK( tTransformed.get_region_from_raycast( tInside ) == mtk::Mesh_Region::INSIDE );
        CHECK( tTransformed.get_region_from_raycast( tOutside ) == mtk::Mesh_Region::OUTSIDE );

        for ( uint tPass = 0; tPass < 2; ++tPass )
        {
            for ( uint f = 0; f < tOriginal.get_number_of_facets(); ++f )
            {
                const Matrix< DDRMat > tOriginalCoords = tOriginal.get_facet( f ).get_vertex_coords();
                const Matrix< DDRMat > tActual         = tTransformed.get_facet( f ).get_vertex_coords();

                for ( uint d = 0; d < 3; ++d )
                {
                    for ( uint v = 0; v < 3; ++v )
                    {
                        // Facet coordinate matrices store vertices in rows.
                        const real tExpected = ( d + 2.0 ) * tOriginalCoords( v, d ) + 10.0 * ( d + 1.0 );
                        CHECK( tActual( v, d ) == Approx( tExpected ).margin( 1e-12 ) );
                    }
                }
            }

            tTransformed.set_vertex_displacement( 0, { { 1.0 }, { 2.0 }, { 3.0 } } );
            tTransformed.reset_coordinates();
        }

        CHECK( tTransformed.get_region_from_raycast( tInside ) == mtk::Mesh_Region::INSIDE );
    }

    // Whitespace and inline comments must not alter the dimensionality, facet
    // connectivity, or coordinates of either supported OBJ geometry dimension.
    TEST_CASE( "SDF OBJ tokenization preserves two- and three-dimensional geometry", "[sdf][sdf-loader-regression]" )
    {
        const std::string           tDataPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/";
        const Vector< std::string > tNames    = { "rhombus", "tetrahedron" };

        for ( uint i = 0; i < tNames.size(); ++i )
        {
            Object tOriginal( tDataPath + tNames( i ) + ".obj" );
            Object tWhitespace( tDataPath + tNames( i ) + "_whitespace.obj" );
            REQUIRE( tWhitespace.get_spatial_dimension() == i + 2 );
            REQUIRE( tWhitespace.get_number_of_facets() == tOriginal.get_number_of_facets() );

            for ( uint f = 0; f < tOriginal.get_number_of_facets(); ++f )
            {
                const Matrix< DDRMat > tExpected = tOriginal.get_facet( f ).get_vertex_coords();
                const Matrix< DDRMat > tActual   = tWhitespace.get_facet( f ).get_vertex_coords();
                CHECK( norm( tActual - tExpected ) < 1e-14 );
            }
        }
    }

    // Reject invalid records and undersized transform vectors before indexing or
    // constructing facets from partially initialized coordinate arrays.
    TEST_CASE( "SDF object loaders reject incomplete coordinates and transforms", "[sdf][sdf-loader-regression]" )
    {
        const std::string tDataPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/";
        CHECK_THROWS( Object( tDataPath + "malformed_vertex.obj" ) );
        CHECK_THROWS( Object( tDataPath + "inconsistent_vertex.obj" ) );

        for ( const char* tName : { "tetrahedron.obj", "unit_box.stl" } )
        {
            CHECK_THROWS( Object( tDataPath + tName, 1e-8, { 0.0, 0.0 }, { 1.0, 1.0, 1.0 } ) );
            CHECK_THROWS( Object( tDataPath + tName, 1e-8, { 0.0, 0.0, 0.0 }, { 1.0, 1.0 } ) );
        }
    }
}    // namespace moris::sdf
