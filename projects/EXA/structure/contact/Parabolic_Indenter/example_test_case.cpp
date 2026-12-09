/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <catch.hpp>

#include <cmath>
#include <set>

#include "cl_Logger.hpp"                  // MRS/IOS/src
#include "cl_MTK_Exodus_IO_Helper.hpp"    // MTK/src
#include "cl_Communication_Tools.hpp"     // MRS/COM/src

#include "cl_Matrix.hpp"
#include "fn_norm.hpp"

using namespace moris;

//---------------------------------------------------------------

// global variable for interpolation order
uint gInterpolationOrder;

// flag to print reference values
bool gPrintReferenceValues = false;

// text case index
uint gCaseIndex;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

extern "C" void check_results()
{

    // derive case index from linear/nonlinear string
    std::string tLinearNonlinear;

    switch ( gCaseIndex )
    {
        case 0:
            tLinearNonlinear = "Linear";
            break;
        case 1:
            tLinearNonlinear = "NonLinear";
            break;
        default:
            MORIS_ERROR( false, "check_results: gCaseIndex needs to be 0 or 1" );
    }

    std::string tExoFileName =
            "Parabolic_Indenter_" + tLinearNonlinear + "_Case_" + std::to_string( gCaseIndex ) + ".e-s.0000";

    MORIS_LOG_INFO( " " );
    MORIS_LOG_INFO( "Checking Results - Test Case %d on %i processor.", gCaseIndex, par_size() );
    MORIS_LOG_INFO( " " );

    // open and query exodus output file (set verbose to true to get basic mesh information)
    moris::mtk::Exodus_IO_Helper tExoIO( tExoFileName.c_str(), 0, false, false );

    // define reference node IDs
    // test case                          0    1
    Vector< uint > tReferenceNodeId = { 294, 104 };

    const uint tDispXIndex = 2;    // gCaseIndex = 0: IQIDispX, gCaseIndex = 1: IQIDispTopX
    const uint tDispYIndex = 3;    // gCaseIndex = 0: IQIDispY, gCaseIndex = 1: IQIDispTopY

    if ( gPrintReferenceValues )
    {
        std::cout << "Test case index: " << gCaseIndex << '\n';

        uint tNumDims  = tExoIO.get_number_of_dimensions();
        uint tNumNodes = tExoIO.get_number_of_nodes();
        uint tNumElems = tExoIO.get_number_of_elements();

        std::cout << "Number of dimensions: " << tNumDims << '\n';
        std::cout << "Number of nodes     : " << tNumNodes << '\n';
        std::cout << "Number of elements  : " << tNumElems << '\n';

        // coordinates of reference point
        moris::print( tExoIO.get_nodal_coordinate( tReferenceNodeId( gCaseIndex ) ), "Coordinates of reference point" );

        // time value for reference time step
        std::cout << "Time value: " << std::scientific << std::setprecision( 15 ) << tExoIO.get_time_value() << '\n';

        // solution of reference point at reference time step
        std::cout << "Displacement at reference point: " << std::scientific << std::setprecision( 15 ) <<    //
                tExoIO.get_nodal_field_value( tReferenceNodeId( gCaseIndex ), tDispXIndex, 0 ) << "," <<     //
                tExoIO.get_nodal_field_value( tReferenceNodeId( gCaseIndex ), tDispYIndex, 0 ) << '\n';

        return;
    }

    // define reference values for dimension, number of nodes and number of elements
    // test case                            0    1
    Vector< uint > tReferenceNumDims  = { 2, 2 };
    Vector< uint > tReferenceNumNodes = { 313, 313 };
    Vector< uint > tReferenceNumElems = { 192, 192 };
    Vector< uint > tReferenceNumUniquePositions = { 207, 207 };    // unique physical node positions (serial mesh)

    // check dimension, number of nodes and number of elements
    uint tNumDims  = tExoIO.get_number_of_dimensions();
    uint tNumNodes = tExoIO.get_number_of_nodes();
    uint tNumElems = tExoIO.get_number_of_elements();

    MORIS_LOG_INFO( "Check number of dimensions: reference %12d, actual %12d, percent error %12.5e.",
            tReferenceNumDims( gCaseIndex ),
            tNumDims,
            std::abs( ( tNumDims - tReferenceNumDims( gCaseIndex ) ) / tReferenceNumDims( gCaseIndex ) * 100.0 ) );

    REQUIRE( tNumDims == tReferenceNumDims( gCaseIndex ) );

    // global counts: parallel exodus output renumbers node ids per rank and duplicates
    // interface positions, so unique PHYSICAL positions (coordinates) are the ground truth
    // (serial: 313 nodes at 207 unique positions; element ids are disjoint across ranks)
    MORIS_LOG_INFO( "Rank-local exodus counts: nodes %d, elements %d", tNumNodes, tNumElems );

    Matrix< IdMat > tLocalNodeIds = tExoIO.get_node_ids();
    Matrix< IdMat > tLocalElemIds = tExoIO.get_elem_ids();

    Matrix< DDRMat > tLocalCoords( 2, tLocalNodeIds.n_cols() );
    for ( uint tI = 0; tI < tLocalNodeIds.n_cols(); ++tI )
    {
        Matrix< DDRMat > tCoord = tExoIO.get_nodal_coordinate( tLocalNodeIds( tI ) );
        tLocalCoords( 0, tI )   = tCoord( 0 );
        tLocalCoords( 1, tI )   = tCoord( 1 );
    }

    Vector< Matrix< DDRMat > > tGatheredCoords;
    Vector< Matrix< IdMat > >  tGatheredElemIds;
    gatherv_mats< DDRMat >( tLocalCoords, tGatheredCoords, 0 );
    gatherv_mats< IdMat >( tLocalElemIds, tGatheredElemIds, 0 );

    Matrix< DDRMat > tUniqueCounts( 2, 1, 0.0 );
    if ( par_rank() == 0 )
    {
        std::set< std::pair< lint, lint > > tUniquePositions;
        for ( auto const &tCoordMat : tGatheredCoords )
        {
            for ( uint tJ = 0; tJ < tCoordMat.n_cols(); ++tJ )
            {
                tUniquePositions.insert( { std::llround( tCoordMat( 0, tJ ) * 1.0e9 ),
                        std::llround( tCoordMat( 1, tJ ) * 1.0e9 ) } );
            }
        }

        std::set< moris_id > tUniqueElemIds;
        for ( auto const &tIdMat : tGatheredElemIds )
        {
            for ( uint tI = 0; tI < tIdMat.n_rows(); ++tI )
            {
                for ( uint tJ = 0; tJ < tIdMat.n_cols(); ++tJ )
                {
                    tUniqueElemIds.insert( tIdMat( tI, tJ ) );
                }
            }
        }

        tUniqueCounts( 0, 0 ) = (real)tUniquePositions.size();
        tUniqueCounts( 1, 0 ) = (real)tUniqueElemIds.size();
    }
    broadcast_mat( tUniqueCounts, 0 );

    MORIS_LOG_INFO( "Check node positions:       reference %12d, unique global %12d, percent error %12.5e.",
            tReferenceNumUniquePositions( gCaseIndex ),
            (uint)tUniqueCounts( 0, 0 ),
            std::abs( ( tUniqueCounts( 0, 0 ) - tReferenceNumUniquePositions( gCaseIndex ) ) / tReferenceNumUniquePositions( gCaseIndex ) * 100.0 ) );
    MORIS_LOG_INFO( "Check number of elements:   reference %12d, unique global %12d, percent error %12.5e.",
            tReferenceNumElems( gCaseIndex ),
            (uint)tUniqueCounts( 1, 0 ),
            std::abs( ( tUniqueCounts( 1, 0 ) - tReferenceNumElems( gCaseIndex ) ) / tReferenceNumElems( gCaseIndex ) * 100.0 ) );

    REQUIRE( (uint)tUniqueCounts( 0, 0 ) == tReferenceNumUniquePositions( gCaseIndex ) );
    REQUIRE( (uint)tUniqueCounts( 1, 0 ) == tReferenceNumElems( gCaseIndex ) );

    // define reference coordinates for node aNodeId
    Vector< Matrix< DDRMat > > tReferenceCoordinate;

    tReferenceCoordinate.push_back( { { +5.000000000000000e-01 }, { +4.000000000000000e-01 } } );    // test case 0 (unique position, finite fields)
    tReferenceCoordinate.push_back( { { +5.000000000000000e-01 }, { +7.000000000000000e-01 } } );    // test case 1 (unique position, finite fields)

    // find the reference node by coordinates: parallel exodus output renumbers node ids per
    // partition, so the serial node id is not portable across proc counts
    bool tHasRefNode = tExoIO.has_node_with_coords( tReferenceCoordinate( gCaseIndex ) );

    Matrix< DDRMat > tHolderFlags;
    allgather_scalar< DDRMat >( tHasRefNode ? 1.0 : 0.0, tHolderFlags );

    real     tNumHolders = 0.0;
    moris_id tHolderRank = 0;
    for ( moris_id tIp = 0; tIp < par_size(); ++tIp )
    {
        if ( tHolderFlags( tIp, 0 ) > 0.5 )
        {
            tNumHolders += 1.0;
            tHolderRank = tIp;
        }
    }

    // the reference node is held by at least one rank (partition-boundary nodes may be held by several)
    REQUIRE( tNumHolders >= 1.0 );

    Matrix< DDRMat > tActualCoordinate( 2, 1, 0.0 );
    if ( tHasRefNode )
    {
        tActualCoordinate = tExoIO.get_nodal_coordinate_at_coords( tReferenceCoordinate( gCaseIndex ) );
    }
    broadcast_mat( tActualCoordinate, (moris_index)tHolderRank );

    real tRelDiffNorm = moris::norm( tActualCoordinate - tReferenceCoordinate( gCaseIndex ) ) / moris::norm( tReferenceCoordinate( gCaseIndex ) );

    MORIS_LOG_INFO( "Check nodal x-coordinates:  reference %12.5e, actual %12.5e, percent error %12.5e.",
            tReferenceCoordinate( gCaseIndex )( 0 ),
            tActualCoordinate( 0 ),
            std::abs( tActualCoordinate( 0 ) - tReferenceCoordinate( gCaseIndex )( 0 ) ) / moris::norm( tReferenceCoordinate( gCaseIndex ) ) * 100.0 );
    MORIS_LOG_INFO( "Check nodal y-coordinates:  reference %12.5e, actual %12.5e, percent error %12.5e.",
            tReferenceCoordinate( gCaseIndex )( 1 ),
            tActualCoordinate( 1 ),
            std::abs( tActualCoordinate( 1 ) - tReferenceCoordinate( gCaseIndex )( 1 ) ) / moris::norm( tReferenceCoordinate( gCaseIndex ) ) * 100.0 );

    REQUIRE( tRelDiffNorm < 1.0e-5 );

    // check time value for time step index 0
    Vector< real > tReferenceTime;
    tReferenceTime.push_back( 1.000000000000000e+01 );    // test case 0
    tReferenceTime.push_back( 1.000000000000000e+01 );    // test case 1

    real tActualTime = tExoIO.get_time_value();

    real tRelTimeDifference = std::abs( ( tActualTime - tReferenceTime( gCaseIndex ) ) / tReferenceTime( gCaseIndex ) );

    MORIS_LOG_INFO( "Check time:                 reference %12.5e, actual %12.5e, percent error %12.5e.",
            tReferenceTime( gCaseIndex ),
            tActualTime,
            tRelTimeDifference * 100.0 );

    REQUIRE( tRelTimeDifference < 1.0e-8 );

    // check displacements at node aNodeId in first time step (displacements are 3,4,5th nodal fields, first time step has index 0)
    Vector< Matrix< DDRMat > > tReferenceDisplacement;

    tReferenceDisplacement.push_back( { { -1.439861480715260e-05 }, { -1.683498912015020e-02 } } );    // test case 0 (node at 0.5/0.4)
    tReferenceDisplacement.push_back( { { -5.869404739150410e-06 }, { -3.903732896654760e-02 } } );    // test case 1 (node at 0.5/0.7)

    // displacement read on the holder rank, broadcast to all ranks (active at every proc count)
    Matrix< DDRMat > tActualDisplacement( 2, 1, 0.0 );
    if ( tHasRefNode )
    {
        tActualDisplacement( 0 ) = tExoIO.get_nodal_field_value_by_coords( tReferenceCoordinate( gCaseIndex ), tDispXIndex, 0 );
        tActualDisplacement( 1 ) = tExoIO.get_nodal_field_value_by_coords( tReferenceCoordinate( gCaseIndex ), tDispYIndex, 0 );
    }
    broadcast_mat( tActualDisplacement, (moris_index)tHolderRank );

    REQUIRE( std::isfinite( tActualDisplacement( 0 ) ) );
    REQUIRE( std::isfinite( tActualDisplacement( 1 ) ) );

    real tRelDispDifference = norm( tActualDisplacement - tReferenceDisplacement( gCaseIndex ) ) / norm( tReferenceDisplacement( gCaseIndex ) );

    MORIS_LOG_INFO( "Check nodal displacements:  reference %12.5e, actual %12.5e, percent error %12.5e.",
            norm( tReferenceDisplacement( gCaseIndex ) ),
            norm( tActualDisplacement ),
            tRelDispDifference * 100.0 );

    REQUIRE( tRelDispDifference < 1.0e-5 );
}

//---------------------------------------------------------------

TEST_CASE( "Parabolic_Indenter_Linear",
        "[moris],[example],[structure],[linear]" )
{
#ifdef MORIS_HAVE_ARBORX

    // define command line call
    int argc = 2;

    char tString1[] = "";
    char tString2[] = "./Parabolic_Indenter_Linear.so";

    char *argv[ 2 ] = { tString1, tString2 };

    // set interpolation order
    gInterpolationOrder = 1;

    // set case index
    gCaseIndex = 0;

    MORIS_LOG_INFO( " " );
    MORIS_LOG_INFO( "Executing Parabolic_Indenter_Linear: Interpolation order 1 - %i Processors.", par_size() );
    MORIS_LOG_INFO( " " );

    // call to performance manager main interface
    fn_WRK_Workflow_Main_Interface( argc, argv );

    // check results
    check_results();

#else
    MORIS_LOG_INFO( " " );
    MORIS_LOG_INFO( "Parabolic_Indenter_Linear: Example skipped as Arborx not installed" );
    MORIS_LOG_INFO( " " );
#endif
}

//---------------------------------------------------------------

TEST_CASE( "Parabolic_Indenter_NonLinear",
        "[moris],[example],[structure],[nonlinear]" )
{
#ifdef MORIS_HAVE_ARBORX

    // define command line call
    int argc = 2;

    char tString1[] = "";
    char tString2[] = "./Parabolic_Indenter_NonLinear.so";

    char *argv[ 2 ] = { tString1, tString2 };

    // set interpolation order
    gInterpolationOrder = 1;

    // set case index
    gCaseIndex = 1;

    MORIS_LOG_INFO( " " );
    MORIS_LOG_INFO( "Executing Parabolic_Indenter_NonLinear: Interpolation order 1 - %i Processors.", par_size() );
    MORIS_LOG_INFO( " " );

    // call to performance manager main interface
    fn_WRK_Workflow_Main_Interface( argc, argv );

    // check results
    check_results();

#else
    MORIS_LOG_INFO( " " );
    MORIS_LOG_INFO( "Parabolic_Indenter_NonLinear: Example skipped as Arborx not installed" );
    MORIS_LOG_INFO( " " );
#endif
}
