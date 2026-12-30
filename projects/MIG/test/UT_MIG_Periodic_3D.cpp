/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_MIG_Periodic_3D.cpp
 *
 */

#include <memory>
#include <string>
#include <unordered_map>

#include "catch.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "cl_MTK_Mesh_Manager.hpp"
#include "cl_Parameter_List.hpp"

// Exercise the element search without building a periodic mesh.
#define private public
#include "cl_MIG_Periodic_3D.hpp"
#undef private

namespace moris::mig
{
    // Every cut polygon must keep the identifier of its own cluster pair, since
    // the double sided clusters are assembled by grouping these identifiers.
    TEST_CASE( "MIG periodic search identifies cluster pairs", "[MIG],[MIG_Periodic_3D]" )
    {
        const Matrix< DDRMat >           tTriangle = { { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } };
        const Matrix< DDRMat >           tShifted  = { { 0.1, 1.1, 0.1 }, { 0.1, 0.1, 1.1 } };
        const Vector< Matrix< DDRMat > > tFirstCells( 2, tTriangle );
        const Vector< Matrix< DDRMat > > tSecondCells( 1, tShifted );

        const Vector< moris_index > tFirstClusters  = { 0, 1 };
        const Vector< moris_index > tSecondClusters = { 1 };

        Periodic_3D                tPeriodic;
        Vector< Matrix< DDRMat > > tPolygons;
        Vector< moris_index >      tIdentifiers;
        tPeriodic.elementwise_bruteforce_search(
                tFirstCells,
                tFirstClusters,
                tSecondCells,
                tSecondClusters,
                tPolygons,
                tIdentifiers );

        // identifier = first cluster * number of cells + second cluster
        REQUIRE( tPolygons.size() == 2 );
        REQUIRE( tIdentifiers.size() == 2 );
        CHECK( tIdentifiers( 0 ) == 1 );
        CHECK( tIdentifiers( 1 ) == 3 );
    }
}    // namespace moris::mig
