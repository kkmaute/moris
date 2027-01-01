/*
 * Copyright (c) 2027 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 */
#include "catch.hpp"
#include "cl_Matrix.hpp"
#include "fn_trans.hpp"
#include "op_plus.hpp"
#include "op_times.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace moris
{
    namespace
    {
        /// Deterministic entries of both signs without a simple pattern.
        real
        entry( uint aIndex )
        {
            return std::sin( 1.7 * aIndex + 0.3 );
        }

        Matrix< DDRMat >
        create_matrix( uint aNumRows, uint aNumCols, uint aOffset )
        {
            Matrix< DDRMat > tMatrix( aNumRows, aNumCols );
            for ( uint j = 0; j < aNumCols; ++j )
            {
                for ( uint i = 0; i < aNumRows; ++i )
                {
                    tMatrix( i, j ) = entry( aOffset + i + j * aNumRows );
                }
            }
            return tMatrix;
        }

        /// Largest error of a product relative to a plain sum over its terms.
        real
        product_error(
                const Matrix< DDRMat >& aProduct,
                const Matrix< DDRMat >& aA,
                const Matrix< DDRMat >& aB,
                real                    aFactor = 1.0 )
        {
            REQUIRE( aProduct.n_rows() == aA.n_rows() );
            REQUIRE( aProduct.n_cols() == aB.n_cols() );

            real tError = 0.0;
            for ( uint j = 0; j < aB.n_cols(); ++j )
            {
                for ( uint i = 0; i < aA.n_rows(); ++i )
                {
                    real tSum = 0.0;
                    for ( uint k = 0; k < aA.n_cols(); ++k )
                    {
                        tSum += aA( i, k ) * aB( k, j );
                    }
                    tError = std::max( tError, std::abs( aProduct( i, j ) - aFactor * tSum ) );
                }
            }
            return tError;
        }
    }    // namespace

    // Exercise the matrix interface on both sides of the size limits at which
    // the implementation changes between loops and BLAS.
    TEST_CASE( "LINALG small and large matrix products", "[linalgebra],[small_products]" )
    {
        for ( uint m : { 1, 2, 3, 4, 5, 6, 8, 13, 24, 40 } )
        {
            for ( uint n : { 1, 2, 3, 7, 8, 9, 16, 33 } )
            {
                for ( uint k : { 1, 2, 3, 4, 6, 9, 20 } )
                {
                    INFO( "rows=" << m << " columns=" << n << " terms=" << k );

                    const Matrix< DDRMat > tA      = create_matrix( m, k, 0 );
                    const Matrix< DDRMat > tB      = create_matrix( k, n, 5 );
                    const Matrix< DDRMat > tATrans = trans( tA );
                    const Matrix< DDRMat > tBTrans = trans( tB );
                    const real             tEps    = 1e-14 * k;

                    // all combinations of transposed factors
                    CHECK( product_error( Matrix< DDRMat >( tA * tB ), tA, tB ) <= tEps );
                    CHECK( product_error( Matrix< DDRMat >( trans( tATrans ) * tB ), tA, tB ) <= tEps );
                    CHECK( product_error( Matrix< DDRMat >( tA * trans( tBTrans ) ), tA, tB ) <= tEps );
                    CHECK( product_error( Matrix< DDRMat >( trans( tATrans ) * trans( tBTrans ) ), tA, tB ) <= tEps );

                    // scaled product
                    CHECK( product_error( Matrix< DDRMat >( -2.5 * ( trans( tATrans ) * tB ) ), tA, tB, -2.5 ) <= 3.0 * tEps );

                    // accumulation in an existing matrix, including a product with the matrix itself
                    Matrix< DDRMat > tSum = tA * tB;
                    tSum += tA * tB;
                    CHECK( product_error( tSum, tA, tB, 2.0 ) <= 2.0 * tEps );

                    Matrix< DDRMat >       tSquare = create_matrix( n, n, 3 );
                    const Matrix< DDRMat > tFactor = tSquare;
                    tSquare                        = tSquare * tSquare;
                    CHECK( product_error( tSquare, tFactor, tFactor ) <= 1e-14 * n );
                }
            }
        }

        // a product without terms is zero
        const Matrix< DDRMat > tNoCols( 3, 0 );
        const Matrix< DDRMat > tNoRows( 0, 2 );
        const Matrix< DDRMat > tZero = tNoCols * tNoRows;
        REQUIRE( tZero.n_rows() == 3 );
        REQUIRE( tZero.n_cols() == 2 );
        CHECK( std::all_of( tZero.data(), tZero.data() + 6, []( real aValue ) { return aValue == 0.0; } ) );
    }

#ifdef MORIS_USE_ARMA

    // Call the loops directly: debug builds do not use them for products of
    // matrices, and the interface above does not cover all BLAS arguments.
    TEST_CASE( "LINALG loops for small products follow BLAS conventions", "[linalgebra],[small_products]" )
    {
        const real tNaN = std::numeric_limits< real >::quiet_NaN();

        // value of unused entries between columns, which must not be changed
        const real tGuard = 1234.5;

        for ( bool tTransA : { false, true } )
        {
            for ( uint m : { 0, 1, 2, 3, 4, 5, 6, 8, 11 } )
            {
                for ( uint k : { 0, 1, 2, 3, 6, 9 } )
                {
                    // A is stored with two additional rows
                    const uint          tLdA = ( tTransA ? k : m ) + 2;
                    std::vector< real > tA( tLdA * std::max( m, k ) + 1, tNaN );

                    auto tIndexA = [ & ]( uint aI, uint aK ) { return tTransA ? aK + aI * tLdA : aI + aK * tLdA; };
                    for ( uint i = 0; i < m; ++i )
                    {
                        for ( uint l = 0; l < k; ++l )
                        {
                            tA[ tIndexA( i, l ) ] = entry( i + 20 * l );
                        }
                    }

                    for ( real tAlpha : { 1.0, -0.75 } )
                    {
                        for ( real tBeta : { 0.0, 1.0, 0.5 } )
                        {
                            INFO( "transA=" << tTransA << " m=" << m << " k=" << k << " alpha=" << tAlpha << " beta=" << tBeta );

                            // zero beta must overwrite the result without reading it
                            const real tInitial = tBeta == 0.0 ? tNaN : 2.0;
                            const real tOffset  = tBeta == 0.0 ? 0.0 : 2.0 * tBeta;

                            // matrix product
                            for ( bool tTransB : { false, true } )
                            {
                                for ( uint n : { 0, 1, 2, 5, 8 } )
                                {
                                    const uint          tLdB = ( tTransB ? n : k ) + 1;
                                    const uint          tLdC = m + 1;
                                    std::vector< real > tB( tLdB * std::max( n, k ) + 1, tNaN );
                                    std::vector< real > tC( tLdC * n + 1, tGuard );

                                    auto tIndexB = [ & ]( uint aK, uint aJ ) { return tTransB ? aJ + aK * tLdB : aK + aJ * tLdB; };
                                    for ( uint j = 0; j < n; ++j )
                                    {
                                        for ( uint l = 0; l < k; ++l )
                                        {
                                            tB[ tIndexB( l, j ) ] = entry( 7 + l + 10 * j );
                                        }
                                        std::fill_n( tC.begin() + j * tLdC, m, tInitial );
                                    }

                                    small_products::matrix_product(
                                            tTransA, tTransB, m, n, k, tAlpha, tA.data(), tLdA, tB.data(), tLdB, tBeta, tC.data(), tLdC );

                                    bool tCorrect = tC.back() == tGuard;
                                    for ( uint j = 0; j < n; ++j )
                                    {
                                        for ( uint i = 0; i < m; ++i )
                                        {
                                            real tExpected = tOffset;
                                            for ( uint l = 0; l < k; ++l )
                                            {
                                                tExpected += tAlpha * tA[ tIndexA( i, l ) ] * tB[ tIndexB( l, j ) ];
                                            }
                                            tCorrect = tCorrect && std::abs( tC[ i + j * tLdC ] - tExpected ) <= 1e-13;
                                        }
                                        tCorrect = tCorrect && tC[ m + j * tLdC ] == tGuard;
                                    }

                                    INFO( "transB=" << tTransB << " n=" << n );
                                    CHECK( tCorrect );
                                }
                            }

                            // matrix-vector product; op(A) has m rows and k columns
                            std::vector< real > tX( k + 1, tNaN );
                            std::vector< real > tY( m + 1, tInitial );
                            tY[ m ] = tGuard;
                            for ( uint l = 0; l < k; ++l )
                            {
                                tX[ l ] = entry( 3 + l );
                            }

                            small_products::matrix_vector_product(
                                    tTransA, tTransA ? k : m, tTransA ? m : k, tAlpha, tA.data(), tLdA, tX.data(), tBeta, tY.data() );

                            bool tCorrect = tY[ m ] == tGuard;
                            for ( uint i = 0; i < m; ++i )
                            {
                                real tExpected = tOffset;
                                for ( uint l = 0; l < k; ++l )
                                {
                                    tExpected += tAlpha * tA[ tIndexA( i, l ) ] * tX[ l ];
                                }
                                tCorrect = tCorrect && std::abs( tY[ i ] - tExpected ) <= 1e-13;
                            }
                            CHECK( tCorrect );
                        }
                    }
                }
            }
        }
    }

#endif
}    // namespace moris
