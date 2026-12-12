/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_FEM_Cluster_Time_History.cpp
 *
 */

#include <limits>

#include "catch.hpp"
#include "cl_FEM_Cluster_Time_History.hpp"
#include "fn_norm.hpp"

namespace moris::fem
{
    using Point_Values = Cluster_Time_History::Integration_Point_Values;

    // A Newton trial owns its snapshot; neither caller edits nor rejected trials
    // may change the accepted coefficients used by the following assembly.
    TEST_CASE( "Cluster coefficient history accepts only committed snapshots", "[FEM][ClusterTimeHistory]" )
    {
        Cluster_Time_History tHistory;
        Matrix< DDRMat >     tInitial = { { 1.0, 2.0 }, { 3.0, 4.0 } };
        tHistory.initialize( "velocity", 0.0, tInitial );
        tInitial.fill( -1.0 );
        CHECK( tHistory.values( "velocity", 0.0 )( 0, 1 ) == 2.0 );

        Matrix< DDRMat > tTrial = { { 5.0, 6.0 }, { 7.0, 8.0 } };
        tHistory.stage( "velocity", 0.0, 0.1, tTrial );
        tTrial.fill( -2.0 );
        CHECK_THROWS( tHistory.values( "velocity", 0.1 ) );
        CHECK( tHistory.values( "velocity", 0.0 )( 1, 0 ) == 3.0 );
        tHistory.rollback( "velocity" );
        CHECK_THROWS( tHistory.commit( "velocity" ) );

        tTrial = { { 9.0, 10.0 }, { 11.0, 12.0 } };
        tHistory.stage( "velocity", 0.0, 0.1, tTrial );
        tHistory.stage( "velocity", 0.0, 0.1, 2.0 * tTrial );
        tHistory.commit( "velocity" );
        CHECK( norm( tHistory.values( "velocity", 0.1 ) - 2.0 * tTrial ) == 0.0 );
        CHECK( tHistory.start( "velocity", 0.1 ) == 0.0 );
        CHECK( tHistory.values( "velocity", 0.0 )( 0, 0 ) == 1.0 );

        tHistory.stage( "velocity", 0.1, 0.3, tTrial );
        tHistory.commit( "velocity" );
        CHECK( tHistory.start( "velocity", 0.3 ) == 0.1 );
        CHECK( tHistory.values( "velocity", 0.3 )( 1, 1 ) == 12.0 );
        CHECK_THROWS( tHistory.commit( "velocity" ) );
    }

    // Multiple integration elements can use the same local quadrature ordinal.
    // Tensor states retain their shapes and are isolated by name, cell and point.
    TEST_CASE( "Cluster integration point history preserves complete tensor snapshots", "[FEM][ClusterTimeHistory]" )
    {
        Cluster_Time_History tHistory;
        const Point_Values   tInitial = {
            { { 0, 0 }, Matrix< DDRMat >{ { 0.0, 1.0 }, { 2.0, 3.0 } } },
            { { 0, 1 }, Matrix< DDRMat >{ { 4.0, 5.0 }, { 6.0, 7.0 } } },
            { { 1, 0 }, Matrix< DDRMat >{ { 8.0, 9.0 }, { 10.0, 11.0 } } }
        };
        tHistory.initialize( "plastic_strain", 0.0, tInitial );
        Point_Values tTrial = tInitial;
        tTrial.at( { 0, 0 } ).fill( 12.0 );
        tTrial.at( { 1, 0 } ).fill( 14.0 );
        tHistory.stage( "plastic_strain", 0.0, 0.2, tTrial );
        tTrial.at( { 0, 0 } ).fill( 99.0 );
        tHistory.commit( "plastic_strain" );

        CHECK( tHistory.values( "plastic_strain", 0.2, { 0, 0 } )( 1, 1 ) == 12.0 );
        CHECK( tHistory.values( "plastic_strain", 0.2, { 1, 0 } )( 0, 0 ) == 14.0 );
        CHECK( tHistory.values( "plastic_strain", 0.2, { 0, 1 } )( 1, 0 ) == 6.0 );
        CHECK( norm( tHistory.values( "plastic_strain", 0.0, { 0, 0 } ) - tInitial.at( { 0, 0 } ) ) == 0.0 );
        CHECK( tHistory.start( "plastic_strain", 0.2 ) == 0.0 );
        CHECK_THROWS( tHistory.values( "plastic_strain", 0.2, { 1, 1 } ) );
        CHECK( tHistory.integration_point_values( "plastic_strain", 0.2 ).size() == 3 );

        // Reject an incomplete Newton traversal without destroying a valid trial.
        tHistory.stage( "plastic_strain", 0.2, 0.5, tTrial );
        Point_Values tIncomplete = tTrial;
        tIncomplete.erase( { 0, 1 } );
        CHECK_THROWS( tHistory.stage( "plastic_strain", 0.2, 0.5, tIncomplete ) );
        tHistory.commit( "plastic_strain" );
        CHECK( tHistory.values( "plastic_strain", 0.5, { 0, 0 } )( 0, 0 ) == 99.0 );
        CHECK( tHistory.start( "plastic_strain", 0.5 ) == 0.2 );
    }

    // A simplified uniaxial plastic update illustrates the storage contract:
    // an overly large Newton trial must not accumulate plastic strain into the
    // next trial. This tests state acceptance, not a MORIS constitutive model.
    TEST_CASE( "Cluster point history rolls back unconverged plastic updates", "[FEM][ClusterTimeHistory]" )
    {
        Cluster_Time_History tHistory;
        const Point_Values   tInitial = {
            { { 0, 0 }, Matrix< DDRMat >{ { 0.0 } } },
            { { 1, 0 }, Matrix< DDRMat >{ { 0.01 } } }
        };
        tHistory.initialize( "plastic_strain", 0.0, tInitial );

        Point_Values tTrial        = tHistory.integration_point_values( "plastic_strain", 0.0 );
        tTrial.at( { 0, 0 } )( 0 ) = 0.03;
        tTrial.at( { 1, 0 } )( 0 ) = 0.05;
        tHistory.stage( "plastic_strain", 0.0, 1.0, tTrial );
        tHistory.rollback( "plastic_strain" );
        CHECK( tHistory.values( "plastic_strain", 0.0, { 1, 0 } )( 0 ) == 0.01 );
        CHECK_THROWS( tHistory.values( "plastic_strain", 1.0, { 0, 0 } ) );

        // The smaller accepted trial is elastic: retain the preceding plastic
        // strain at each point, rather than the discarded trial's values.
        tTrial = tHistory.integration_point_values( "plastic_strain", 0.0 );
        tHistory.stage( "plastic_strain", 0.0, 1.0, tTrial );
        tHistory.commit( "plastic_strain" );
        CHECK( tHistory.values( "plastic_strain", 1.0, { 0, 0 } )( 0 ) == 0.0 );
        CHECK( tHistory.values( "plastic_strain", 1.0, { 1, 0 } )( 0 ) == 0.01 );
    }

    // Mode, shape and point identity must remain stable. Failed validation must
    // preserve both the accepted state and the last complete trial snapshot.
    TEST_CASE( "Cluster history rejects incompatible layouts and invalid time slabs", "[FEM][ClusterTimeHistory]" )
    {
        Cluster_Time_History   tHistory;
        const Matrix< DDRMat > tCoefficients = { { 1.0, 2.0 } };
        const Point_Values     tPoints       = { { { 0, 3 }, Matrix< DDRMat >{ { 4.0 } } } };
        const real             tInfinity     = std::numeric_limits< real >::infinity();
        CHECK_THROWS( tHistory.initialize( "", 0.0, tCoefficients ) );
        CHECK_THROWS( tHistory.initialize( "bad", tInfinity, tPoints ) );
        CHECK_THROWS( tHistory.stage( "bad", 0.0, 0.0, tPoints ) );
        CHECK_THROWS( tHistory.stage( "bad", 1.0, 0.0, tCoefficients ) );
        CHECK_THROWS( tHistory.stage( "bad", 0.0, tInfinity, tPoints ) );
        CHECK_THROWS( tHistory.stage( "bad", 0.0, 1.0, Matrix< DDRMat >{} ) );
        CHECK_THROWS( tHistory.stage( "bad", 0.0, 1.0, Point_Values{} ) );
        const Point_Values tEmptyPoint = { { { 0, 3 }, Matrix< DDRMat >{} } };
        CHECK_THROWS( tHistory.stage( "bad", 0.0, 1.0, tEmptyPoint ) );

        tHistory.initialize( "velocity", 0.0, tCoefficients );
        tHistory.initialize( "plastic_strain", 0.0, tPoints );
        CHECK_THROWS( tHistory.initialize( "velocity", 0.0, tCoefficients ) );
        CHECK_THROWS( tHistory.values( "plastic_strain", 0.0 ) );
        CHECK_THROWS( tHistory.integration_point_values( "velocity", 0.0 ) );
        CHECK_THROWS( tHistory.stage( "velocity", 0.0, 1.0, tPoints ) );
        CHECK_THROWS( tHistory.stage( "plastic_strain", 0.0, 1.0, tCoefficients ) );
        CHECK_THROWS( tHistory.stage( "velocity", 0.0, 1.0, Matrix< DDRMat >{ { 1.0 }, { 2.0 } } ) );
        const Point_Values tOtherPoint = { { { 1, 3 }, Matrix< DDRMat >{ { 4.0 } } } };
        CHECK_THROWS( tHistory.stage( "plastic_strain", 0.0, 1.0, tOtherPoint ) );
        const Point_Values tOtherShape = { { { 0, 3 }, Matrix< DDRMat >{ { 4.0, 5.0 } } } };
        CHECK_THROWS( tHistory.stage( "plastic_strain", 0.0, 1.0, tOtherShape ) );

        tHistory.stage( "velocity", 0.0, 1.0, tCoefficients );
        CHECK_THROWS( tHistory.stage( "velocity", 1.0, 2.0, tCoefficients ) );
        CHECK_THROWS( tHistory.stage( "velocity", 0.0, 1.0, tPoints ) );
        tHistory.commit( "velocity" );
        CHECK( tHistory.values( "velocity", 1.0 )( 1 ) == 2.0 );
        CHECK_THROWS( tHistory.stage( "velocity", 0.0, 1.0, tCoefficients ) );
        CHECK_THROWS( tHistory.stage( "velocity", 2.0, 3.0, tCoefficients ) );
    }

    // Adjoint resets preserve accepted and trial data of either representation;
    // clearing the whole trajectory discards both and permits a fresh layout.
    TEST_CASE( "Cluster history separates adjoint resets from both forward representations", "[FEM][ClusterTimeHistory]" )
    {
        Cluster_Time_History   tHistory;
        const Matrix< DDRMat > tCoefficients = { { 1.0, 2.0 } };
        const Point_Values     tPoints       = { { { 2, 3 }, Matrix< DDRMat >{ { 4.0, 5.0 } } } };
        tHistory.initialize( "velocity", 0.0, tCoefficients );
        tHistory.initialize( "plastic_strain", 0.0, tPoints );
        tHistory.stage( "velocity", 0.0, 0.1, 2.0 * tCoefficients );
        tHistory.stage( "plastic_strain", 0.0, 0.1, tPoints );
        tHistory.set_adjoint( "velocity", 0.0, { 2, 3 }, tCoefficients );
        tHistory.set_adjoint( "plastic_strain", 0.0, { 2, 3 }, tPoints.at( { 2, 3 } ) );
        tHistory.clear_adjoint();
        CHECK( tHistory.take_adjoint( "plastic_strain", 0.0, { 2, 3 } ).numel() == 0 );
        CHECK( tHistory.take_adjoint( "velocity", 0.0, { 2, 3 } ).numel() == 0 );
        CHECK( norm( tHistory.values( "velocity", 0.0 ) - tCoefficients ) == 0.0 );
        CHECK( tHistory.values( "plastic_strain", 0.0, { 2, 3 } )( 1 ) == 5.0 );
        tHistory.commit( "velocity" );
        tHistory.commit( "plastic_strain" );
        CHECK( tHistory.values( "velocity", 0.1 )( 0 ) == 2.0 );
        CHECK( tHistory.values( "plastic_strain", 0.1, { 2, 3 } )( 0 ) == 4.0 );

        tHistory.stage( "velocity", 0.1, 0.2, tCoefficients );
        tHistory.clear();
        CHECK_THROWS( tHistory.values( "velocity", 0.1 ) );
        CHECK_THROWS( tHistory.values( "plastic_strain", 0.1, { 2, 3 } ) );
        CHECK_THROWS( tHistory.commit( "velocity" ) );
        tHistory.initialize( "velocity", 0.0, tPoints );
        CHECK( tHistory.values( "velocity", 0.0, { 2, 3 } )( 1 ) == 5.0 );
    }
}    // namespace moris::fem
