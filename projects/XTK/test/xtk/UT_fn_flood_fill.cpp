/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_fn_flood_fill.cpp
 *
 */

#include "catch.hpp"


#include "fn_MTK_mesh_flood_fill.hpp"

// XTKL: Mesh Includes
// #include "cl_MTK_Enums.hpp"

#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "linalg_typedefs.hpp"

#include "op_equal_equal.hpp"
#include "fn_all_true.hpp"

namespace moris::mtk
{

    TEST_CASE( "Generic Floodfill Consecutive Subdomain", "[GEN_FLOOD_FILL]" )
    {
        // This test case colors a 6 element mesh with 2 possible phase indices (0,1)
        // (element id, phase index)
        // *-------*-------*-------*
        // |       |       |       |
        // |  0,1  |  1,0  |  2,1  |
        // |       |       |       |
        // *-------*-------*-------* *-------*
        // |       |       |       | |       |
        // |  3,1  |  4,0  |  5,0  | |  6,0  |
        // |       |       |       | |       |
        // *-------*-------*-------* *-------*
        //
        // Element 6 shows up in the element to element connectivity but I am not interested in considering it
        // This considers a part of the subdomain but the one outside of the subdomain is at the end. Next test will consider

        // Element to Element Connectivity
        const moris_index  tNoNeighbor = std::numeric_limits< moris_index >::max();
        Matrix< IndexMat > tElementToElement( 7, 3 );
        tElementToElement.fill( tNoNeighbor );
        tElementToElement( 0, 0 ) = 1;
        tElementToElement( 0, 1 ) = 3;
        tElementToElement( 1, 0 ) = 0;
        tElementToElement( 1, 1 ) = 2;
        tElementToElement( 1, 2 ) = 4;
        tElementToElement( 2, 0 ) = 1;
        tElementToElement( 2, 1 ) = 5;
        tElementToElement( 3, 0 ) = 0;
        tElementToElement( 3, 1 ) = 4;
        tElementToElement( 4, 0 ) = 1;
        tElementToElement( 4, 1 ) = 3;
        tElementToElement( 4, 2 ) = 5;
        tElementToElement( 5, 0 ) = 2;
        tElementToElement( 5, 1 ) = 4;
        tElementToElement( 5, 2 ) = 6;
        tElementToElement( 6, 0 ) = 5;

        // Element Phase Indices
        Vector< moris_index > tElementPhase = { 1, 0, 1, 1, 0, 0, 0 };

        SECTION( "Include all elements" )
        {
            // Active Element Indices (all of them in this case)
            Vector< moris_index > tActiveElements = { 0, 1, 2, 3, 4, 5, 6 };

            Vector< moris_index > tIncludedElementMarker( 7, 1 );    // mark all elements as included

            // Run flood fill Algorithm
            moris_index        tMaxSubphase;
            Matrix< IndexMat > tElementSubphase = flood_fill( tElementToElement,
                    tElementPhase,
                    tActiveElements,
                    tIncludedElementMarker,
                    tNoNeighbor,
                    tMaxSubphase,
                    true );

            Matrix< IndexMat > tExpElementSubphase( 7, 1 );
            tExpElementSubphase( 0, 0 ) = 0;
            tExpElementSubphase( 1, 0 ) = 1;
            tExpElementSubphase( 2, 0 ) = 2;
            tExpElementSubphase( 3, 0 ) = 0;
            tExpElementSubphase( 4, 0 ) = 1;
            tExpElementSubphase( 5, 0 ) = 1;
            tExpElementSubphase( 6, 0 ) = 1;

            REQUIRE( tElementSubphase.numel() == tExpElementSubphase.numel() );
            CHECK( all_true( tElementSubphase == tExpElementSubphase ) );
            CHECK( tMaxSubphase == 2 );
        }
        SECTION( "Excluding element 6" )
        {
            // Active Element Indices (all of them in this case)
            Vector< moris_index > tActiveElements = { 0, 1, 2, 3, 4, 5 };

            Vector< moris_index > tIncludedElementMarker( 7, 1 );    // mark all elements as included
            tIncludedElementMarker( 6 ) = 0;                         // overwrite element 6 and say don't include it

            // Run flood fill Algorithm
            moris_index        tMaxSubphase;
            Matrix< IndexMat > tElementSubphase = flood_fill( tElementToElement,
                    tElementPhase,
                    tActiveElements,
                    tIncludedElementMarker,
                    tNoNeighbor,
                    tMaxSubphase );

            Matrix< IndexMat > tExpElementSubphase( 6, 1 );
            tExpElementSubphase( 0, 0 ) = 0;
            tExpElementSubphase( 1, 0 ) = 1;
            tExpElementSubphase( 2, 0 ) = 2;
            tExpElementSubphase( 3, 0 ) = 0;
            tExpElementSubphase( 4, 0 ) = 1;
            tExpElementSubphase( 5, 0 ) = 1;

            REQUIRE( tElementSubphase.numel() == tExpElementSubphase.numel() );
            CHECK( all_true( tElementSubphase == tExpElementSubphase ) );
            CHECK( tMaxSubphase == 2 );
        }
    }

    TEST_CASE( "Generic Floodfill Nonconsectives Subdomain", "[NC_FLOOD_FILL]" )
    {
        // This test case colors a 6 element mesh with 2 possible phase indices (0,1)
        // (element id, phase index)
        // *-------*-------*-------*
        // |       |       |       |
        // |  0,1  |  6,0  |  2,1  |
        // |       |       |       |
        // *-------*-------*-------*-------*
        // |       |  (i)  |       |       |
        // |  3,1  |  4,1  |  5,1  |  1,0  |
        // |       |       |       |       |
        // *-------*-------*-------*-------*
        //
        // Ignoring element 4 (i)

        // Element to Element Connectivity
        const moris_index  tNoNeighbor = std::numeric_limits< moris_index >::max();
        Matrix< IndexMat > tElementToElement( 7, 3 );
        tElementToElement.fill( tNoNeighbor );
        tElementToElement( 0, 0 ) = 3;
        tElementToElement( 0, 1 ) = 6;
        tElementToElement( 1, 0 ) = 5;
        tElementToElement( 2, 0 ) = 6;
        tElementToElement( 2, 1 ) = 5;
        tElementToElement( 3, 0 ) = 4;
        tElementToElement( 3, 1 ) = 0;
        tElementToElement( 4, 0 ) = 3;
        tElementToElement( 4, 1 ) = 5;
        tElementToElement( 4, 2 ) = 6;
        tElementToElement( 5, 0 ) = 4;
        tElementToElement( 5, 1 ) = 2;
        tElementToElement( 6, 0 ) = 0;
        tElementToElement( 6, 1 ) = 2;
        tElementToElement( 6, 2 ) = 4;

        // Element Phase Indices
        Vector< moris_index > tElementPhase = { 1, 0, 1, 1, 1, 1, 0 };

        // Active Element Indices (all except the ignored element 4)
        // Note in this case they are not sequential
        Vector< moris_index > tActiveElements = { 0, 6, 2, 3, 5, 1 };

        Vector< moris_index > tIncludedElementMarker( 7, 1 );    // mark all elements as included
        tIncludedElementMarker( 4 ) = 0;                         // overwrite element 4 and say don't include it

        // Run flood fill Algorithm
        moris_index        tMaxSubphase;
        Matrix< IndexMat > tElementSubphase = flood_fill( tElementToElement,
                tElementPhase,
                tActiveElements,
                tIncludedElementMarker,
                tNoNeighbor,
                tMaxSubphase );

        Matrix< IndexMat > tExpElementSubphase( 6, 1 );
        tExpElementSubphase( 0, 0 ) = 0;
        tExpElementSubphase( 1, 0 ) = 1;
        tExpElementSubphase( 2, 0 ) = 2;
        tExpElementSubphase( 3, 0 ) = 0;
        tExpElementSubphase( 4, 0 ) = 2;
        tExpElementSubphase( 5, 0 ) = 3;

        REQUIRE( tElementSubphase.numel() == tExpElementSubphase.numel() );
        CHECK( all_true( tElementSubphase == tExpElementSubphase ) );
        CHECK( tMaxSubphase == 3 );
    }

}    // namespace moris::mtk
