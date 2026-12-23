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
#include <algorithm>
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "paths.hpp"

#include "linalg_typedefs.hpp"
#include "op_minus.hpp"
#include "op_less.hpp"
#include "fn_norm.hpp"
#include "fn_comp_abs.hpp"
#include "fn_dot.hpp"
#include "fn_all_true.hpp"

#include "cl_SDF_Facet_Vertex.hpp"
#include "cl_SDF_Line.hpp"
#include "cl_SDF_Object.hpp"
#include "fn_SDF_Raycast.hpp"

namespace moris::sdf
{
    TEST_CASE( "SDF vertex rotations support two and three dimensions", "[gen],[sdf],[vertex rotation]" )
    {
        // A quarter turn about the z axis maps (1, 2, z) to (-2, 1, z).
        for ( uint tDimension = 2; tDimension <= 3; ++tDimension )
        {
            Matrix< DDRMat > tCoordinates( tDimension, 1 );
            for ( uint i = 0; i < tDimension; ++i )
            {
                tCoordinates( i ) = i + 1.0;
            }
            Facet_Vertex tVertex( 0, tCoordinates );

            Matrix< DDRMat > tRotation( tDimension, tDimension, 0.0 );
            tRotation( 0, 1 ) = -1.0;
            tRotation( 1, 0 ) = 1.0;
            if ( tDimension == 3 )
            {
                tRotation( 2, 2 ) = 1.0;
            }
            tVertex.rotate_node_coords( tRotation );

            CHECK( tVertex.get_coord( 0 ) == Approx( -2.0 ) );
            CHECK( tVertex.get_coord( 1 ) == Approx( 1.0 ) );
            if ( tDimension == 3 )
            {
                CHECK( tVertex.get_coord( 2 ) == Approx( 3.0 ) );
            }
        }
    }

    TEST_CASE( "SDF::Object()", "[gen], [sdf], [object transformation test]" )
    {
        real tEpsilon = 1e-9;

        // create a 2D object
        std::string tObjectPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj";
        Object      tObject( tObjectPath );

        // expected results
        Matrix< DDRMat > tRotationCoordsExpected = { { 0.3535533906, 0.3535533906 }, { -0.3535533906, 0.3535533906 } };
        Matrix< DDRMat > tResetCoordsExpected    = { { 0.5, 0.0 }, { 0.0, 0.5 } };
        Matrix< DDRMat > tShiftCoordsExpected    = { { -0.25, 0.75 }, { -0.75, 0.25 } };
        Matrix< DDRMat > tScaleCoordsExpected    = { { -1.0, 0.0 }, { 0.0, -0.25 } };

        // rotate the object by 45 degrees and get the first facet
        Matrix< DDRMat > tRotationMatrix = { { 0.7071067812, -0.7071067812 }, { 0.7071067812, 0.7071067812 } };
        tObject.rotate( tRotationMatrix );
        Matrix< DDRMat > tFacetCoords = tObject.get_facet( 0 ).get_vertex_coords();

        // check rotation
        CHECK( all_true( comp_abs( tFacetCoords - tRotationCoordsExpected ) < tEpsilon ) );

        // reset and get first facet coordinates
        tObject.reset_coordinates();
        tFacetCoords = tObject.get_facet( 0 ).get_vertex_coords();

        // check reset
        CHECK( all_true( comp_abs( tFacetCoords - tResetCoordsExpected ) < tEpsilon ) );

        // shift the object and get the second facet
        Vector< real > tShift = { -0.25, 0.25 };
        tObject.shift( tShift );
        tFacetCoords = tObject.get_facet( 1 ).get_vertex_coords();

        // check shift
        CHECK( all_true( comp_abs( tFacetCoords - tShiftCoordsExpected ) < tEpsilon ) );

        // reset
        tObject.reset_coordinates();

        // scale the object and get the third facet
        Vector< real > tScale = { 2.0, 0.5 };
        tObject.scale( tScale );
        tFacetCoords = tObject.get_facet( 2 ).get_vertex_coords();

        // check scale
        CHECK( all_true( comp_abs( tFacetCoords - tScaleCoordsExpected ) < tEpsilon ) );

        // reset
        tObject.reset_coordinates();
    }
    //-------------------------------------------------------------------------------

    // ASCII STL is always three-dimensional. Constructor transforms must affect
    // every facet and remain the baseline restored by reset_coordinates().
    TEST_CASE( "SDF STL initializes dimension and constructor transforms", "[sdf][sdf-loader-regression]" )
    {
        const std::string tPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/unit_box.stl";
        Object            tOriginal( tPath );
        Object            tTransformed( tPath, { 10.0, 20.0, 30.0 }, { 2.0, 3.0, 4.0 } );
        REQUIRE( tOriginal.get_dimension() == 3 );
        REQUIRE( tTransformed.get_dimension() == 3 );
        REQUIRE( tOriginal.get_num_facets() == 12 );
        REQUIRE( tTransformed.get_num_facets() == tOriginal.get_num_facets() );

        // The transformed unit cube occupies [10,12] x [20,23] x [30,34].
        Matrix< DDRMat > tInside  = { { 10.4 }, { 20.9 }, { 31.6 } };
        Matrix< DDRMat > tOutside = { { 13.0 }, { 20.9 }, { 31.6 } };
        CHECK( raycast_point( tTransformed, tInside ) == INSIDE );
        CHECK( raycast_point( tTransformed, tOutside ) == OUTSIDE );

        for ( uint tPass = 0; tPass < 2; ++tPass )
        {
            for ( uint f = 0; f < tOriginal.get_num_facets(); ++f )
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

            tTransformed.shift( { 1.0, 2.0, 3.0 } );
            tTransformed.reset_coordinates();
        }

        CHECK( raycast_point( tTransformed, tInside ) == INSIDE );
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
            REQUIRE( tWhitespace.get_dimension() == i + 2 );
            REQUIRE( tWhitespace.get_num_facets() == tOriginal.get_num_facets() );

            for ( uint f = 0; f < tOriginal.get_num_facets(); ++f )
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
            CHECK_THROWS( Object( tDataPath + tName, { 0.0, 0.0 }, { 1.0, 1.0, 1.0 } ) );
            CHECK_THROWS( Object( tDataPath + tName, { 0.0, 0.0, 0.0 }, { 1.0, 1.0 } ) );
        }
    }
}    // namespace moris::sdf
