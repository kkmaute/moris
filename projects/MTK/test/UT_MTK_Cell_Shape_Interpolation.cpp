/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_MTK_Cell_Shape_Interpolation.cpp
 *
 */

#include "catch.hpp"
#include "cl_Communication_Tools.hpp"

// base class
#include "cl_MTK_Mesh_Factory.hpp"
#include "cl_MTK_Cell.hpp"
#include "cl_MTK_Mesh_Core_STK.hpp"
#include "cl_MTK_Cell_STK.hpp"
#include "cl_MTK_Enums.hpp"
#include "cl_MTK_Vertex_STK.hpp"
#include "cl_MTK_Cell_Info_Quad4.hpp"
#include "cl_MTK_Cell_Info_Tri3.hpp"
#include "cl_MTK_Cell_Info_Hex8.hpp"
#include "cl_MTK_Cell_Info_Tet4.hpp"
#include "cl_MTK_Cell_Info.hpp"
#include "cl_MTK_Space_Interpolator.hpp"

// linalg includes
#include "cl_Matrix.hpp"
#include "op_equal_equal.hpp"
#include "fn_all_true.hpp"
#include "fn_reindex_mat.hpp"

namespace moris::mtk
{

    TEST_CASE( "MTK Hex8 Rectangular", "[MTK],[Rect_Hex8]" )
    {
        if ( par_size() <= 1 )
        {
            // define a HEX8 space element, i.e. space coordinates xHat
            Matrix< DDRMat > tXHat = { { 0.0, 0.0, 0.0 },
                { 1.2, 0.0, 0.0 },
                { 1.2, 1.0, 0.0 },
                { 0.0, 1.0, 0.0 },
                { 0.0, 0.0, 1.5 },
                { 1.2, 0.0, 1.5 },
                { 1.2, 1.0, 1.5 },
                { 0.0, 1.0, 1.5 } };

            // the HEX8 interpolation element in space and time param coordinates xiHat
            Matrix< DDRMat > tXiHat = { { -1.0, -1.0, -1.0 },
                { 1.0, -1.0, -1.0 },
                { 1.0, 1.0, -1.0 },
                { -1.0, 1.0, -1.0 },
                { -1.0, -1.0, 1.0 },
                { 1.0, -1.0, 1.0 },
                { 1.0, 1.0, 1.0 },
                { -1.0, 1.0, 1.0 } };

            // integration mesh interpolation rule
            Interpolation_Rule tInterpRule( Geometry_Type::HEX,
                    Interpolation_Type::LAGRANGE,
                    Interpolation_Order::LINEAR,
                    Interpolation_Type::LAGRANGE,
                    Interpolation_Order::QUADRATIC );

            // create a space interpolator
            Space_Interpolator tSpaceInterpolator( tInterpRule );

            // set the coefficients xHat, tHat
            tSpaceInterpolator.set_space_coeff( tXHat );

            // set the coefficients xiHat, tauHat
            tSpaceInterpolator.set_space_param_coeff( tXiHat );

            // Interpolation location
            Matrix< DDRMat > tX = { { 0.4 }, { 0.4 }, { 0.4 } };

            // Set the space
            tSpaceInterpolator.set_space( tX );

            // calculating det J and inv J
            real             tDetJ   = tSpaceInterpolator.space_det_J();
            Matrix< DDRMat > tInvJac = tSpaceInterpolator.inverse_space_jacobian();

            // setting rectangular space interpolator ----------

            // create a space interpolator
            Space_Interpolator tSpaceInterpolatorRect(
                    tInterpRule,
                    CellShape::RECTANGULAR );

            // set the coefficients xHat, tHat
            tSpaceInterpolatorRect.set_space_coeff( tXHat );

            // set the coefficients xiHat, tauHat
            tSpaceInterpolatorRect.set_space_param_coeff( tXiHat );

            // Set the space
            tSpaceInterpolatorRect.set_space( tX );

            // calculating detJ and inv J using rectangular calc
            real             tDetJ_Rect   = tSpaceInterpolatorRect.space_det_J();
            Matrix< DDRMat > tInvJac_Rect = tSpaceInterpolatorRect.inverse_space_jacobian();

            // checking det J calc
            CHECK( tDetJ == Approx( tDetJ_Rect ) );

            // checking inverse jacobian
            for ( uint i = 0; i <= 2; i++ )
            {
                for ( uint j = 0; j <= 2; j++ )
                {
                    CHECK( tInvJac( i, j ) == Approx( tInvJac_Rect( i, j ) ).margin( MORIS_REAL_EPS ) );
                }
            }
        }
    }

    TEST_CASE( "MTK Quad4 Rectangular", "[MTK],[Rect_Quad4]" )
    {
        if ( par_size() <= 1 )
        {
            // define a QUAD4 space element, i.e. space coordinates xHat
            Matrix< DDRMat > tXHat = { { 0.0, 0.0 }, { 1.0, 0.0 }, { 1.0, 1.5 }, { 0.0, 1.5 } };

            // the QUAD4 interpolation element in space and time param coordinates xiHat
            Matrix< DDRMat > tXiHat = { { -1.0, -1.0 }, { 1.0, -1.0 }, { 1.0, 1.0 }, { -1.0, 1.0 } };

            // integration mesh interpolation rule
            Interpolation_Rule tInterpRule( Geometry_Type::QUAD,
                    Interpolation_Type::LAGRANGE,
                    Interpolation_Order::LINEAR,
                    Interpolation_Type::LAGRANGE,
                    Interpolation_Order::QUADRATIC );

            // create a space interpolator
            Space_Interpolator tSpaceInterpolator( tInterpRule );

            // set the coefficients xHat, tHat
            tSpaceInterpolator.set_space_coeff( tXHat );

            // set the coefficients xiHat, tauHat
            tSpaceInterpolator.set_space_param_coeff( tXiHat );

            // Interpolation location
            Matrix< DDRMat > tX = { { 0.4 }, { 0.4 } };

            // Set the space
            tSpaceInterpolator.set_space( tX );

            // calculating detJ and the inverse jacobian
            real             tDetJ   = tSpaceInterpolator.space_det_J();
            Matrix< DDRMat > tInvJac = tSpaceInterpolator.inverse_space_jacobian();

            // setting rectangular space interpolator ----------

            // create a space interpolator
            Space_Interpolator tSpaceInterpolatorRect(
                    tInterpRule,
                    CellShape::RECTANGULAR );

            // set the coefficients xHat, tHat
            tSpaceInterpolatorRect.set_space_coeff( tXHat );

            // set the coefficients xiHat, tauHat
            tSpaceInterpolatorRect.set_space_param_coeff( tXiHat );

            // Set the space
            tSpaceInterpolatorRect.set_space( tX );

            // calculating detJ and inv J using rectangular calc
            real             tDetJ_Rect   = tSpaceInterpolatorRect.space_det_J();
            Matrix< DDRMat > tInvJac_Rect = tSpaceInterpolatorRect.inverse_space_jacobian();

            // checking det j
            CHECK( tDetJ == Approx( tDetJ_Rect ) );

            // checking inverse jacobian
            for ( uint i = 0; i <= 1; i++ )
            {
                for ( uint j = 0; j <= 1; j++ )
                {
                    CHECK( tInvJac( i, j ) == Approx( tInvJac_Rect( i, j ) ).margin( MORIS_REAL_EPS ) );
                }
            }
        }
    }

    //------------------------------------------------------------------------------

    namespace
    {
        void check_equal( const Matrix< DDRMat >& aFirst, const Matrix< DDRMat >& aSecond )
        {
            REQUIRE( aFirst.n_rows() == aSecond.n_rows() );
            REQUIRE( aFirst.n_cols() == aSecond.n_cols() );
            for ( uint iRow = 0; iRow < aFirst.n_rows(); iRow++ )
            {
                for ( uint iCol = 0; iCol < aFirst.n_cols(); iCol++ )
                {
                    CHECK( aFirst( iRow, iCol ) == Approx( aSecond( iRow, iCol ) ).margin( MORIS_REAL_EPS ) );
                }
            }
        }
    }    // namespace

    //------------------------------------------------------------------------------

    // The interpolator keeps the space Jacobian of affine cells when only the evaluation point changes. Compare an
    // interpolator that is moved from point to point, and from cell to cell, with a new one for every evaluation.
    TEST_CASE( "MTK space Jacobian after changing the evaluation point", "[MTK],[Space_Jacobian_Point]" )
    {
        // geometry, shape, order, and vertices of a cell
        struct Cell_Case
        {
            Geometry_Type       mGeometry;
            CellShape           mShape;
            Interpolation_Order mOrder;
            Matrix< DDRMat >    mXHat;
        };

        const auto tCase = GENERATE(
                Cell_Case{ Geometry_Type::LINE, CellShape::GENERAL, Interpolation_Order::LINEAR, { { 0.5 }, { 2.0 } } },
                Cell_Case{ Geometry_Type::LINE, CellShape::GENERAL, Interpolation_Order::QUADRATIC, { { 0.5 }, { 2.0 }, { 1.4 } } },
                Cell_Case{ Geometry_Type::TRI, CellShape::GENERAL, Interpolation_Order::LINEAR, { { 0.0, 0.1 }, { 2.0, 0.3 }, { 0.4, 1.5 } } },
                Cell_Case{ Geometry_Type::QUAD, CellShape::RECTANGULAR, Interpolation_Order::LINEAR, { { 0.0, 0.0 }, { 1.2, 0.0 }, { 1.2, 0.7 }, { 0.0, 0.7 } } },
                Cell_Case{ Geometry_Type::QUAD, CellShape::GENERAL, Interpolation_Order::LINEAR, { { 0.0, 0.0 }, { 1.2, 0.1 }, { 1.7, 1.4 }, { -0.2, 0.8 } } },
                Cell_Case{ Geometry_Type::TET, CellShape::GENERAL, Interpolation_Order::LINEAR, { { 0.0, 0.0, 0.0 }, { 0.3, -1.2, 0.1 }, { 1.1, 0.2, 0.0 }, { 0.2, 0.1, 0.9 } } },
                Cell_Case{ Geometry_Type::HEX, CellShape::RECTANGULAR, Interpolation_Order::LINEAR, { { 0.0, 0.0, 0.0 }, { 1.2, 0.0, 0.0 }, { 1.2, 0.7, 0.0 }, { 0.0, 0.7, 0.0 }, { 0.0, 0.0, 1.5 }, { 1.2, 0.0, 1.5 }, { 1.2, 0.7, 1.5 }, { 0.0, 0.7, 1.5 } } },
                Cell_Case{ Geometry_Type::HEX, CellShape::GENERAL, Interpolation_Order::LINEAR, { { 0.0, 0.0, 0.0 }, { 1.2, 0.1, 0.0 }, { 1.4, 0.9, 0.1 }, { 0.0, 0.7, 0.0 }, { 0.0, 0.0, 1.5 }, { 1.2, 0.0, 1.1 }, { 1.2, 0.7, 1.7 }, { 0.2, 0.7, 1.5 } } } );
        CAPTURE( static_cast< uint >( tCase.mGeometry ), static_cast< uint >( tCase.mShape ), tCase.mXHat.n_rows() );

        const Interpolation_Rule tRule(
                tCase.mGeometry,
                Interpolation_Type::LAGRANGE,
                tCase.mOrder,
                Interpolation_Type::LAGRANGE,
                Interpolation_Order::LINEAR );

        Space_Interpolator tMoved( tRule, tCase.mShape );
        const uint         tNumParamDims = tMoved.get_number_of_param_dimensions();

        // the second cell is larger than the first one, so its Jacobian differs
        for ( const real tScale : { 1.0, 2.5 } )
        {
            const Matrix< DDRMat > tXHat = tScale * tCase.mXHat;
            tMoved.set_space_coeff( tXHat );

            for ( const real tCoordinate : { 0.1, 0.3 } )
            {
                // different coordinates in all directions; inside of simplices as well
                Matrix< DDRMat > tPoint( tNumParamDims, 1 );
                for ( uint iDim = 0; iDim < tNumParamDims; iDim++ )
                {
                    tPoint( iDim ) = tCoordinate / ( iDim + 1.0 );
                }
                tMoved.set_space( tPoint );

                Space_Interpolator tNew( tRule, tCase.mShape );
                tNew.set_space_coeff( tXHat );
                tNew.set_space( tPoint );

                CHECK( tMoved.space_det_J() == Approx( tNew.space_det_J() ) );
                check_equal( tMoved.space_jacobian(), tNew.space_jacobian() );
                check_equal( tMoved.inverse_space_jacobian(), tNew.inverse_space_jacobian() );
                check_equal( tMoved.metric_tensor(), tNew.metric_tensor() );

                // the position always depends on the evaluation point
                check_equal( tMoved.valx(), tNew.valx() );
            }
        }
    }

}    // namespace moris::mtk
