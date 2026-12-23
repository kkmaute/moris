/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_SDF_Core.cpp
 *
 */

#include <string>
#include <catch.hpp>

// core
#include "moris_typedefs.hpp"
#include "paths.hpp"

// comm
#include "cl_Communication_Manager.hpp"    // COM/src
#include "cl_Communication_Tools.hpp"      // COM/src

// linalg
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "op_minus.hpp"
#include "op_equal_equal.hpp"
#include "fn_norm.hpp"
#include "fn_all_true.hpp"

#include "cl_MTK_Mesh_Factory.hpp"

// SDF
#include "cl_SDF_Object.hpp"
#include "fn_SDF_Raycast.hpp"
#include "SDF_Tools.hpp"

namespace moris::sdf
{

    TEST_CASE(
            "gen::sdf::Raycast",
            "[geomeng],[sdf],[Raycaster]" )
    {
        // get root from environment
        std::string tMorisRoot = moris::get_base_moris_dir();

        if ( par_size() == 1 )
        {
            SECTION( "SDF: Raycast Free Function Test - 3D" )
            {
                // create triangle object from object file
                std::string tObjectPath = tMorisRoot + "projects/GEN/SDF/test/data/tetrahedron.obj";
                Object      tObject( tObjectPath );

                // define test point that is inside the object
                Matrix< DDRMat > tTestPoint = {
                    { 0.9 },
                    { 0.6 },
                    { 0.7 }
                };

                // preselect in x direction and ensure they are correct
                Vector< uint > tCandidatesExpected = { 0, 1, 2 };
                Vector< uint > tCandidateTriangles = preselect_triangles( tObject, tTestPoint, 0 );

                REQUIRE( tCandidateTriangles.size() == 3 );
                CHECK( tCandidatesExpected( 0 ) == tCandidateTriangles( 0 ) );
                CHECK( tCandidatesExpected( 1 ) == tCandidateTriangles( 1 ) );
                CHECK( tCandidatesExpected( 2 ) == tCandidateTriangles( 2 ) );

                // repeat for y direction
                tCandidatesExpected = { 0, 1 };
                tCandidateTriangles = preselect_triangles( tObject, tTestPoint, 1 );

                REQUIRE( tCandidateTriangles.size() == 2 );
                CHECK( tCandidatesExpected( 0 ) == tCandidateTriangles( 0 ) );
                CHECK( tCandidatesExpected( 1 ) == tCandidateTriangles( 1 ) );

                // repeat for z direction
                tCandidatesExpected = { 0, 1, 3 };
                tCandidateTriangles = preselect_triangles( tObject, tTestPoint, 2 );

                REQUIRE( tCandidateTriangles.size() == 3 );
                CHECK( tCandidatesExpected( 0 ) == tCandidateTriangles( 0 ) );
                CHECK( tCandidatesExpected( 1 ) == tCandidateTriangles( 1 ) );
                CHECK( tCandidatesExpected( 2 ) == tCandidateTriangles( 2 ) );

                // check for intersection with facets and ensure they are correct
                Vector< Facet* > tIntersectedTriangles           = intersect_triangles( tCandidateTriangles, tObject, tTestPoint, 2 );
                Facet&           tFirstIntersectedFacetExpected  = tObject.get_facet( 0 );
                Facet&           tSecondIntersectedFacetExpected = tObject.get_facet( 3 );

                REQUIRE( tIntersectedTriangles.size() == 2 );
                CHECK( &tFirstIntersectedFacetExpected == tIntersectedTriangles( 0 ) );
                CHECK( &tSecondIntersectedFacetExpected == tIntersectedTriangles( 1 ) );

                // compute the intersection locations and ensure they are correct
                Vector< real > tIntersectionCoordinatesExpected = { 0.408248, 0.88055620439 };
                Vector< real > tIntersectionCoordinates         = intersect_ray_with_facets( tIntersectedTriangles, tTestPoint, 2 );
                REQUIRE( tIntersectionCoordinates.size() == 2 );
                CHECK( std::abs( tIntersectionCoordinates( 0 ) - tIntersectionCoordinatesExpected( 0 ) ) < gSDFepsilon );
                CHECK( std::abs( tIntersectionCoordinates( 1 ) - tIntersectionCoordinatesExpected( 1 ) ) < gSDFepsilon );

                // check if the point is inside and compare it to expectations
                Object_Region tPointIsInside = check_if_node_is_inside_triangles( tIntersectionCoordinates, tTestPoint, 2 );

                CHECK( tPointIsInside == INSIDE );

                // check with the full raycast algorithm and see if they match
                tPointIsInside = raycast_point( tObject, tTestPoint );

                CHECK( tPointIsInside == INSIDE );

                // repeat test for point that is outside
                tTestPoint = {
                    { 0.2 },
                    { 0.6 },
                    { 0.7 }
                };

                tCandidateTriangles = preselect_triangles( tObject, tTestPoint, 2 );

                REQUIRE( tCandidateTriangles.size() == 0 );

                tCandidatesExpected = { 0, 1, 2 };
                tCandidateTriangles = preselect_triangles( tObject, tTestPoint, 0 );

                REQUIRE( tCandidateTriangles.size() == 3 );
                CHECK( tCandidateTriangles( 0 ) == tCandidatesExpected( 0 ) );
                CHECK( tCandidateTriangles( 1 ) == tCandidatesExpected( 1 ) );
                CHECK( tCandidateTriangles( 2 ) == tCandidatesExpected( 2 ) );

                tIntersectedTriangles           = intersect_triangles( tCandidateTriangles, tObject, tTestPoint, 0 );
                tFirstIntersectedFacetExpected  = tObject.get_facet( 1 );
                tSecondIntersectedFacetExpected = tObject.get_facet( 2 );

                REQUIRE( tIntersectedTriangles.size() == 2 );
                CHECK( *( tIntersectedTriangles( 0 ) ) == tFirstIntersectedFacetExpected );
                CHECK( *( tIntersectedTriangles( 1 ) ) == tSecondIntersectedFacetExpected );

                // although two facets are intersected, one of them should produce an error and be removed
                tIntersectionCoordinatesExpected = { 0.715517872727636, 1.284482127272365 };
                tIntersectionCoordinates         = intersect_ray_with_facets( tIntersectedTriangles, tTestPoint, 0 );

                REQUIRE( tIntersectionCoordinates.size() == 2 );
                CHECK( std::abs( tIntersectionCoordinates( 0 ) - tIntersectionCoordinatesExpected( 0 ) ) < gSDFepsilon );
                CHECK( std::abs( tIntersectionCoordinates( 1 ) - tIntersectionCoordinatesExpected( 1 ) ) < gSDFepsilon );

                tPointIsInside = check_if_node_is_inside_triangles( tIntersectionCoordinates, tTestPoint, 0 );

                CHECK( tPointIsInside == OUTSIDE );

                tPointIsInside = raycast_point( tObject, tTestPoint );

                CHECK( tPointIsInside == OUTSIDE );
            }
            SECTION( "SDF: Raycast Free Function Test - 2D" )
            {
                // create triangle object from object file
                std::string tObjectPath = tMorisRoot + "projects/GEN/SDF/test/data/rhombus.obj";
                Object      tObject( tObjectPath );

                // define test point
                Matrix< DDRMat > tTestPoint = { { -.25 }, { -0.3 } };

                // preselect in y direction and ensure the candidates and intersected facets are marked
                Vector< uint >   tIntersectedLines;
                Vector< Facet* > tCandidateLines;
                preselect_lines( tObject, tTestPoint, 1, tIntersectedLines, tCandidateLines );
                uint tIntersectedLinesExpected = 1;

                REQUIRE( tIntersectedLines.size() == 1 );
                REQUIRE( tCandidateLines.size() == 1 );
                CHECK( tIntersectedLines( 0 ) == tIntersectedLinesExpected );
                CHECK( tCandidateLines( 0 ) == &tObject.get_facet( 2 ) );

                // preselect in x direction and ensure the candidates and intersected facets are marked
                preselect_lines( tObject, tTestPoint, 0, tIntersectedLines, tCandidateLines );
                tIntersectedLinesExpected = 3;

                REQUIRE( tIntersectedLines.size() == 1 );
                REQUIRE( tCandidateLines.size() == 1 );
                CHECK( tIntersectedLines( 0 ) == tIntersectedLinesExpected );
                CHECK( tCandidateLines( 0 ) == &tObject.get_facet( 2 ) );

                // intersect the candidate facets and determine the intersection location
                Vector< real > tIntersectionCoordinates        = intersect_ray_with_facets( tCandidateLines, tTestPoint, 0 );
                real           tIntersectionCoordinateExpected = -0.2;

                REQUIRE( tIntersectionCoordinates.size() == 1 );
                CHECK( std::abs( tIntersectionCoordinates( 0 ) - tIntersectionCoordinateExpected ) < gSDFepsilon );

                // determine if the point is inside/outside and check expectation
                Object_Region tRegion = check_if_node_is_inside_lines( tIntersectionCoordinates, tIntersectedLines, tTestPoint, 0 );

                CHECK( tRegion == OUTSIDE );

                // ensure the test gives the same result when the entire algorithm is called at once
                tRegion = raycast_point( tObject, tTestPoint );

                CHECK( tRegion == OUTSIDE );

                // repeat for a point inside the surface
                tTestPoint = { { -.25 }, { 0.2 } };

                preselect_lines( tObject, tTestPoint, 1, tIntersectedLines, tCandidateLines );

                REQUIRE( tCandidateLines.size() == 1 );
                REQUIRE( tIntersectedLines.size() == 0 );
                CHECK( *tCandidateLines( 0 ) == tObject.get_facet( 1 ) );

                tIntersectionCoordinates        = intersect_ray_with_facets( tCandidateLines, tTestPoint, 1 );
                tIntersectionCoordinateExpected = 0.25;

                REQUIRE( tIntersectionCoordinates.size() == 1 );
                CHECK( std::abs( tIntersectionCoordinates( 0 ) - tIntersectionCoordinateExpected ) < gSDFepsilon );

                tRegion = check_if_node_is_inside_lines( tIntersectionCoordinates, tIntersectedLines, tTestPoint, 1 );

                CHECK( tRegion == INSIDE );

                tRegion = raycast_point( tObject, tTestPoint );

                CHECK( tRegion == INSIDE );

                // Repeat with a point that is on a vertex
                tTestPoint = { { 0.0, 0.0 } };

                tRegion = raycast_point( tObject, tTestPoint );

                CHECK( tRegion == INSIDE );
            }
            SECTION( "SDF: Compute distance to facets test - 3D" )
            {
                // create triangle object from object file
                std::string tObjectPath = tMorisRoot + "projects/GEN/SDF/test/data/tetrahedron.obj";
                Object      tObject( tObjectPath );

                // define test point that is inside the object
                Matrix< DDRMat > tTestPoint = {
                    { 0.9 },
                    { 0.6 },
                    { 0.7 }
                };

                real tLineDistanceXExpected = 1.284482127272365;    // facet index = 2
                real tLineDistanceYExpected = 0.919532986470608;    // facet index = 1
                real tLineDistanceZExpected = 0.88055620439;        // facet index = 0

                // compute with raycast function
                Vector< real > tLineDistanceX = compute_distance_to_facets( tObject, tTestPoint, 0 );
                Vector< real > tLineDistanceY = compute_distance_to_facets( tObject, tTestPoint, 1 );
                Vector< real > tLineDistanceZ = compute_distance_to_facets( tObject, tTestPoint, 2 );

                // compare
                REQUIRE( tLineDistanceX.size() == 1 );
                REQUIRE( tLineDistanceY.size() == 1 );
                REQUIRE( tLineDistanceZ.size() == 1 );
                CHECK( std::abs( tLineDistanceX( 0 ) - tLineDistanceXExpected ) < gSDFepsilon );
                CHECK( std::abs( tLineDistanceY( 0 ) - tLineDistanceYExpected ) < gSDFepsilon );
                CHECK( std::abs( tLineDistanceZ( 0 ) - tLineDistanceZExpected ) < gSDFepsilon );
            }
            SECTION( "SDF: Compute distance to facets test - 2D" )
            {
                // create triangle object from object file
                std::string tObjectPath = tMorisRoot + "projects/GEN/SDF/test/data/rhombus.obj";
                Object      tObject( tObjectPath );

                // define test point
                Matrix< DDRMat > tTestPoint = { { -.25 }, { -0.3 } };

                // expected results
                Vector< real > tLineDistanceXExpected = { -0.2, 0.2 };
                Vector< real > tLineDistanceYExpected = { -0.25, 0.25 };

                // compute with raycast
                Vector< real > tLineDistanceX = compute_distance_to_facets( tObject, tTestPoint, 0 );
                Vector< real > tLineDistanceY = compute_distance_to_facets( tObject, tTestPoint, 1 );

                // compare
                REQUIRE( tLineDistanceX.size() == 2 );
                REQUIRE( tLineDistanceY.size() == 2 );
                CHECK( std::abs( tLineDistanceX( 0 ) - tLineDistanceXExpected( 0 ) ) < gSDFepsilon );
                CHECK( std::abs( tLineDistanceX( 1 ) - tLineDistanceXExpected( 1 ) ) < gSDFepsilon );
                CHECK( std::abs( tLineDistanceY( 0 ) - tLineDistanceYExpected( 0 ) ) < gSDFepsilon );
                CHECK( std::abs( tLineDistanceY( 1 ) - tLineDistanceYExpected( 1 ) ) < gSDFepsilon );
            }
        }
    }

    //-------------------------------------------------------------------------------

    // Every rank checks the same local geometry; these tests require no collectives
    // or generated files and therefore also exercise the multi-rank test processes.
    TEST_CASE( "SDF classifies every paired ray interval", "[sdf][sdf-raycast-regression]" )
    {
        Vector< real > tCrossings = { 0.0, 1.0, 3.0, 4.0, 6.0, 7.0 };

        // Inside points cover the first, middle, and last interval. Outside points
        // cover both ends and the gaps, independently of the ray coordinate axis.
        for ( uint tAxis = 0; tAxis < 3; ++tAxis )
        {
            Matrix< DDRMat > tPoint( 3, 1, 0.0 );

            for ( real tCoordinate : { 0.5, 3.5, 6.5 } )
            {
                tPoint( tAxis ) = tCoordinate;
                INFO( "Ray axis " << tAxis << ", interior coordinate " << tCoordinate );
                CHECK( check_if_node_is_inside_triangles( tCrossings, tPoint, tAxis ) == INSIDE );
            }

            for ( real tCoordinate : { -1.0, 2.0, 5.0, 8.0 } )
            {
                tPoint( tAxis ) = tCoordinate;
                INFO( "Ray axis " << tAxis << ", exterior coordinate " << tCoordinate );
                CHECK( check_if_node_is_inside_triangles( tCrossings, tPoint, tAxis ) == OUTSIDE );
            }

            // Preserve the existing strict interval bounds and retry convention
            // for unresolved rays; the fix does not change surface-point policy.
            for ( real tCoordinate : { 0.0, 1.0, 3.0, 4.0, 6.0, 7.0 } )
            {
                tPoint( tAxis ) = tCoordinate;
                CHECK( check_if_node_is_inside_triangles( tCrossings, tPoint, tAxis ) == OUTSIDE );
            }

            Vector< real > tOddCrossings = { 0.0, 1.0, 3.0 };
            Vector< real > tEmptyCrossings;
            CHECK( check_if_node_is_inside_triangles( tOddCrossings, tPoint, tAxis ) == UNSURE );
            CHECK( check_if_node_is_inside_triangles( tEmptyCrossings, tPoint, tAxis ) == UNSURE );
        }
    }

    // Closed disconnected components and a connected concave solid both produce
    // several enter/exit pairs along one ray. Check the helper and full raycast.
    TEST_CASE( "SDF raycasts disconnected and concave solids", "[sdf][sdf-raycast-regression]" )
    {
        const std::string tDataPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/";

        for ( uint tAxis = 0; tAxis < 3; ++tAxis )
        {
            // A cyclic coordinate permutation preserves orientation and moves
            // the fixture's multiple-interval direction onto the requested axis.
            Matrix< DDRMat > tRotation( 3, 3, 0.0 );

            for ( uint d = 0; d < 3; ++d )
            {
                tRotation( ( d + tAxis ) % 3, d ) = 1.0;
            }

            Object tBoxes( tDataPath + "three_boxes.obj" );
            tBoxes.rotate( tRotation );

            for ( real tCoordinate : { 0.5, 3.5, 6.5 } )
            {
                Matrix< DDRMat > tPoint( 3, 1 );
                tPoint( tAxis )             = tCoordinate;
                tPoint( ( tAxis + 1 ) % 3 ) = 0.33;
                tPoint( ( tAxis + 2 ) % 3 ) = 0.42;
                INFO( "Disconnected solid, ray axis " << tAxis << ", coordinate " << tCoordinate );
                CHECK( voxelize( tBoxes, tPoint, tAxis ) == INSIDE );
                CHECK( raycast_point( tBoxes, tPoint ) == INSIDE );
            }

            Object tConcave( tDataPath + "concave_u_prism.obj" );
            tConcave.rotate( tRotation );

            // The first two points are in the two upper arms; the third lies
            // in their connecting bar. The notch and exterior remain outside.
            const Matrix< DDRMat > tOriginalPoints = {
                { 0.5, 2.0, 0.42 },
                { 3.5, 2.0, 0.42 },
                { 2.0, 0.5, 0.42 },
                { 2.0, 2.0, 0.42 },
                { 2.0, -0.5, 0.42 }
            };

            for ( uint i = 0; i < tOriginalPoints.n_rows(); ++i )
            {
                Matrix< DDRMat > tPoint( 3, 1 );

                for ( uint d = 0; d < 3; ++d )
                {
                    tPoint( ( d + tAxis ) % 3 ) = tOriginalPoints( i, d );
                }

                const Object_Region tExpected = i < 3 ? INSIDE : OUTSIDE;
                INFO( "Concave solid, ray axis " << tAxis << ", point " << i );
                CHECK( voxelize( tConcave, tPoint, tAxis ) == tExpected );
                CHECK( raycast_point( tConcave, tPoint ) == tExpected );
            }
        }
    }

    // Identical surfaces with different facet orders must yield the same sorted
    // forward intersections, including when consecutive candidates are rejected.
    TEST_CASE( "SDF forward intersections are invariant to facet order", "[sdf][sdf-raycast-regression]" )
    {
        const std::string              tDataPath            = get_base_moris_dir() + "projects/GEN/SDF/test/data/";
        const Vector< real >           tOrigins             = { -1.0, 0.0, 0.5, 2.0, 6.5, 8.0 };
        const Vector< Vector< real > > tExpectedCoordinates = {
            { 0.0, 1.0, 3.0, 4.0, 6.0, 7.0 },
            { 0.0, 1.0, 3.0, 4.0, 6.0, 7.0 },
            { 1.0, 3.0, 4.0, 6.0, 7.0 },
            { 3.0, 4.0, 6.0, 7.0 },
            { 7.0 },
            {}
        };

        for ( const char* tFixture : { "three_boxes.obj", "three_boxes_permuted.obj" } )
        {
            for ( real tShift : { 0.0, -10.0 } )
            {
                for ( uint tAxis = 0; tAxis < 3; ++tAxis )
                {
                    Object           tObject( tDataPath + tFixture, { tShift, tShift, tShift } );
                    Matrix< DDRMat > tRotation( 3, 3, 0.0 );

                    for ( uint d = 0; d < 3; ++d )
                    {
                        tRotation( ( d + tAxis ) % 3, d ) = 1.0;
                    }

                    tObject.rotate( tRotation );

                    for ( uint i = 0; i < tOrigins.size(); ++i )
                    {
                        Matrix< DDRMat > tPoint( 3, 1 );
                        tPoint( tAxis )             = tOrigins( i ) + tShift;
                        tPoint( ( tAxis + 1 ) % 3 ) = 0.33 + tShift;
                        tPoint( ( tAxis + 2 ) % 3 ) = 0.42 + tShift;

                        INFO( tFixture << ", shift " << tShift << ", ray axis " << tAxis << ", origin " << tOrigins( i ) );
                        const Vector< real > tActual = compute_distance_to_facets( tObject, tPoint, tAxis );
                        REQUIRE( tActual.size() == tExpectedCoordinates( i ).size() );

                        for ( uint j = 0; j < tActual.size(); ++j )
                        {
                            // The API returns axis coordinates, not distances
                            // from the ray origin; points at the origin are kept.
                            CHECK( tActual( j ) == Approx( tExpectedCoordinates( i )( j ) + tShift ).margin( 1e-12 ) );
                            CHECK( tActual( j ) >= tPoint( tAxis ) - 1e-12 );
                        }
                    }
                }
            }
        }
    }
}    // namespace moris::sdf
