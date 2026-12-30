/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_sqrtmat.cpp
 *
 */

#include <catch.hpp>
#include "fn_equal_to.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"
#include "fn_sqrtmat.hpp"
#include "fn_norm.hpp"

namespace moris
{
    TEST_CASE( "moris::sqrtmat", "[linalgebra],[sqrtmat]" )
    {
        SECTION("sqrtmat_real_symmetric" )
        {
            // matrix size
            uint imat = 20;

            Matrix< DDRMat > tA( imat, imat, 0.0 );

            // build symmetric matrix
            tA(0,0) = 2.0*imat;

            for (uint ir=1;ir<imat-1;++ir)
            {
                tA(ir,ir-1)=-1.0*imat;
                tA(ir,ir  )= 2.0*imat;
                tA(ir,ir+1)=-1.0*imat;
            }

            tA(imat-1,imat-2) =-1.0*imat;
            tA(imat-1,imat-1) = 2.0*imat;

            // compute square root - Option 1
            Matrix< DDRMat > tSqrt = moris::sqrtmat(tA);

            // check for accuracy
            real tError = norm( tA - tSqrt*tSqrt);

            REQUIRE( tError < 1e-8 * norm(tA) );

            // compute square root - Option 2
            tSqrt.fill(0.0);
            moris::sqrtmat(tA, tSqrt);

            // check for accuracy
            tError = norm( tA - tSqrt*tSqrt);

            REQUIRE( tError < 1e-8 * norm(tA) );
        }

        SECTION("sqrtmat_real_symmetric" )
        {
            // matrix size
            uint imat = 20;

            Matrix< DDRMat > tA( imat, imat, 0.0 );

            // build non-symmetric matrix
            tA(0,0) = 2.0*imat;

            for (uint ir=1;ir<imat-1;++ir)
            {
                tA(ir,ir-1)=-0.9*imat;
                tA(ir,ir  )= 2.0*imat;
                tA(ir,ir+1)=-1.1*imat;
            }

            tA(imat-1,imat-2) =-1.0*imat;
            tA(imat-1,imat-1) = 2.0*imat;

            // compute square root - Option 1
            Matrix< DDRMat > tSqrt = moris::sqrtmat(tA);

            // check for accuracy
            real tError = norm( tA - tSqrt*tSqrt);

            REQUIRE( tError < 1e-8 * norm(tA) );

            // compute square root - Option 2
            tSqrt.fill(0.0);
            moris::sqrtmat(tA, tSqrt);

            // check for accuracy
            tError = norm( tA - tSqrt*tSqrt);

            REQUIRE( tError < 1e-8 * norm(tA) );
        }

        SECTION( "sqrtmat_zero_matrix" )
        {
            // The root of zero is zero; both interfaces must accept it.
            const Matrix< DDRMat > tZero( 3, 3, 0.0 );

            const Matrix< DDRMat > tSqrt = moris::sqrtmat( tZero );
            REQUIRE( tSqrt.n_rows() == 3 );
            REQUIRE( tSqrt.n_cols() == 3 );
            CHECK( norm( tSqrt ) == 0.0 );

            Matrix< DDRMat > tOutput( 3, 3, 1.0 );
            moris::sqrtmat( tZero, tOutput );
            CHECK( norm( tOutput ) == 0.0 );
        }

        SECTION( "sqrtmat_rejects_complex_root" )
        {
            // A negative eigenvalue has no real principal root. This must be an
            // error in all build types, for diagonal and coupled matrices.
            const Matrix< DDRMat > tDiagonal = { { -4.0, 0.0 }, { 0.0, 9.0 } };
            const Matrix< DDRMat > tCoupled  = { { 1.0, 2.0 }, { 2.0, 1.0 } };

            Matrix< DDRMat > tOutput;
            CHECK_THROWS( Matrix< DDRMat >( moris::sqrtmat( tDiagonal ) ) );
            CHECK_THROWS( moris::sqrtmat( tDiagonal, tOutput ) );
            CHECK_THROWS( Matrix< DDRMat >( moris::sqrtmat( tCoupled ) ) );
            CHECK_THROWS( moris::sqrtmat( tCoupled, tOutput ) );
        }

        SECTION( "sqrtmat_output_aliases_input" )
        {
            Matrix< DDRMat > tA = { { 5.0, 4.0 }, { 4.0, 5.0 } };
            moris::sqrtmat( tA, tA );

            const Matrix< DDRMat > tReference = { { 2.0, 1.0 }, { 1.0, 2.0 } };
            CHECK( norm( tA - tReference ) < 1e-12 );
        }
    }
}

