/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_small_products_Arma.hpp
 *
 */

#ifndef PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SMALL_PRODUCTS_ARMA_HPP_
#define PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SMALL_PRODUCTS_ARMA_HPP_

// This file is included by cl_Matrix_Arma_Dynamic.hpp right after Armadillo and
// must not be included anywhere else.

#include <cstddef>

#include "moris_typedefs.hpp"
#include "assert.hpp"

/**
 * Loops for small dense products.
 *
 * Element evaluation multiplies many matrices with only a few rows and columns,
 * for which the overhead of a BLAS call exceeds the cost of the arithmetic. The
 * functions below follow the BLAS conventions: column-major storage, leading
 * dimensions, and no read of the result if beta is zero. The result must not
 * overlap the operands; Armadillo guarantees this for its BLAS calls.
 */
namespace moris::small_products
{
    /// largest number of entries of a transposed factor, which is copied to the stack
    constexpr std::size_t gMaxBufferSize = 256;

    //------------------------------------------------------------------------------

    /**
     * @brief Decide whether loops are faster than BLAS for op(A) * op(B).
     *
     * The limits are measured with MKL on a Zen 3 processor. They only affect
     * speed and round-off. BLAS treats products with a single term per entry or
     * a single row efficiently, hence their lower limit.
     *
     * @param[in] aM number of rows of the result
     * @param[in] aN number of columns of the result
     * @param[in] aK number of terms per entry
     */
    inline bool
    use_loops_for_matrix_product(
            std::size_t aM,
            std::size_t aN,
            std::size_t aK )
    {
        const std::size_t tMaxWork = ( aM == 1 || aK == 1 ) ? 64 : 1024;

        return aM * aN * aK <= tMaxWork && aM * aK <= gMaxBufferSize;
    }

    /**
     * @brief Decide whether loops are faster than BLAS for op(A) * x.
     *
     * The loops run along the columns of A, which is inefficient for many short
     * columns if A is not transposed. If A is transposed, the sum over a long
     * column is not vectorized.
     *
     * @param[in] aTransA true if A is transposed
     * @param[in] aM number of rows of A
     * @param[in] aN number of columns of A
     */
    inline bool
    use_loops_for_matrix_vector_product(
            bool        aTransA,
            std::size_t aM,
            std::size_t aN )
    {
        if ( aTransA )
        {
            return aM * aN <= ( aM <= 12 ? 512 : 128 );
        }

        return aM * aN <= 512 && ( aN <= 8 || aN <= 2 * aM );
    }

    //------------------------------------------------------------------------------

    /**
     * @brief Scale a vector; zero overwrites previous entries, including NaN.
     */
    inline void
    scale(
            std::size_t aSize,
            double      aBeta,
            double* __restrict__ aY )
    {
        if ( aBeta == 0.0 )
        {
            for ( std::size_t i = 0; i < aSize; ++i )
            {
                aY[ i ] = 0.0;
            }
        }
        else if ( aBeta != 1.0 )
        {
            for ( std::size_t i = 0; i < aSize; ++i )
            {
                aY[ i ] *= aBeta;
            }
        }
    }

    //------------------------------------------------------------------------------

    /**
     * @brief Add alpha * A * op(B) to C, one column of C at a time.
     *
     * @tparam M number of rows if known at compile time, which lets the compiler
     *           unroll the innermost loop; zero if it is given by aM
     * @param[in] aStepRow distance in B between consecutive terms of an entry
     * @param[in] aStepCol distance in B between consecutive columns of op(B)
     */
    template< std::size_t M >
    inline void
    add_product(
            std::size_t   aM,
            std::size_t   aN,
            std::size_t   aK,
            double        aAlpha,
            const double* aA,
            std::size_t   aLdA,
            const double* aB,
            std::size_t   aStepRow,
            std::size_t   aStepCol,
            double* __restrict__ aC,
            std::size_t aLdC )
    {
        const std::size_t tM = M > 0 ? M : aM;

        for ( std::size_t j = 0; j < aN; ++j )
        {
            double* __restrict__ tC = aC + j * aLdC;

            for ( std::size_t k = 0; k < aK; ++k )
            {
                const double  tFactor = aAlpha * aB[ j * aStepCol + k * aStepRow ];
                const double* tA      = aA + k * aLdA;

                for ( std::size_t i = 0; i < tM; ++i )
                {
                    tC[ i ] += tFactor * tA[ i ];
                }
            }
        }
    }

    //------------------------------------------------------------------------------

    /**
     * @brief C = alpha * op(A) * op(B) + beta * C
     *
     * If A is transposed, it must not have more than gMaxBufferSize entries.
     *
     * @param[in] aM number of rows of C
     * @param[in] aN number of columns of C
     * @param[in] aK number of terms per entry
     */
    inline void
    matrix_product(
            bool          aTransA,
            bool          aTransB,
            std::size_t   aM,
            std::size_t   aN,
            std::size_t   aK,
            double        aAlpha,
            const double* aA,
            std::size_t   aLdA,
            const double* aB,
            std::size_t   aLdB,
            double        aBeta,
            double*       aC,
            std::size_t   aLdC )
    {
        MORIS_ASSERT( !aTransA || aM * aK <= gMaxBufferSize,
                "small_products::matrix_product - transposed factor exceeds the buffer size." );

        for ( std::size_t j = 0; j < aN; ++j )
        {
            scale( aM, aBeta, aC + j * aLdC );
        }

        // store the transpose of A explicitly such that its columns are contiguous
        double tBuffer[ gMaxBufferSize ];

        if ( aTransA )
        {
            for ( std::size_t i = 0; i < aM; ++i )
            {
                for ( std::size_t k = 0; k < aK; ++k )
                {
                    tBuffer[ i + k * aM ] = aA[ k + i * aLdA ];
                }
            }

            aA   = tBuffer;
            aLdA = aM;
        }

        const std::size_t tStepRow = aTransB ? aLdB : 1;
        const std::size_t tStepCol = aTransB ? 1 : aLdB;

        // treat the common small numbers of rows, e.g. vector and tensor components, separately
        switch ( aM )
        {
            case 1:
                add_product< 1 >( aM, aN, aK, aAlpha, aA, aLdA, aB, tStepRow, tStepCol, aC, aLdC );
                break;
            case 2:
                add_product< 2 >( aM, aN, aK, aAlpha, aA, aLdA, aB, tStepRow, tStepCol, aC, aLdC );
                break;
            case 3:
                add_product< 3 >( aM, aN, aK, aAlpha, aA, aLdA, aB, tStepRow, tStepCol, aC, aLdC );
                break;
            case 4:
                add_product< 4 >( aM, aN, aK, aAlpha, aA, aLdA, aB, tStepRow, tStepCol, aC, aLdC );
                break;
            case 6:
                add_product< 6 >( aM, aN, aK, aAlpha, aA, aLdA, aB, tStepRow, tStepCol, aC, aLdC );
                break;
            default:
                add_product< 0 >( aM, aN, aK, aAlpha, aA, aLdA, aB, tStepRow, tStepCol, aC, aLdC );
        }
    }

    //------------------------------------------------------------------------------

    /**
     * @brief y = alpha * op(A) * x + beta * y for contiguous vectors
     *
     * @param[in] aM number of rows of A
     * @param[in] aN number of columns of A
     */
    inline void
    matrix_vector_product(
            bool          aTransA,
            std::size_t   aM,
            std::size_t   aN,
            double        aAlpha,
            const double* aA,
            std::size_t   aLdA,
            const double* aX,
            double        aBeta,
            double* __restrict__ aY )
    {
        scale( aTransA ? aN : aM, aBeta, aY );

        for ( std::size_t j = 0; j < aN; ++j )
        {
            const double* tA = aA + j * aLdA;

            if ( aTransA )
            {
                double tSum = 0.0;

                for ( std::size_t i = 0; i < aM; ++i )
                {
                    tSum += tA[ i ] * aX[ i ];
                }

                aY[ j ] += aAlpha * tSum;
            }
            else
            {
                const double tFactor = aAlpha * aX[ j ];

                for ( std::size_t i = 0; i < aM; ++i )
                {
                    aY[ i ] += tFactor * tA[ i ];
                }
            }
        }
    }
}    // namespace moris::small_products

//------------------------------------------------------------------------------

// Without optimization the loops are slower than BLAS; debug builds call BLAS only.
#ifndef MORIS_HAVE_DEBUG

/**
 * Armadillo passes all products of real double matrices to these two functions.
 * The specializations use the loops above for small sizes and BLAS otherwise.
 * They rely on internal interfaces of Armadillo: check them when Armadillo is
 * updated. If it no longer used these functions, only the speed-up would be lost.
 */
namespace arma::blas
{
    template<>
    inline void
    gemm< double >(
            const char*     aTransA,
            const char*     aTransB,
            const blas_int* aM,
            const blas_int* aN,
            const blas_int* aK,
            const double*   aAlpha,
            const double*   aA,
            const blas_int* aLdA,
            const double*   aB,
            const blas_int* aLdB,
            const double*   aBeta,
            double*         aC,
            const blas_int* aLdC )
    {
        if ( moris::small_products::use_loops_for_matrix_product( *aM, *aN, *aK ) )
        {
            moris::small_products::matrix_product(
                    *aTransA != 'N', *aTransB != 'N', *aM, *aN, *aK, *aAlpha, aA, *aLdA, aB, *aLdB, *aBeta, aC, *aLdC );
        }
        else
        {
#ifdef ARMA_USE_FORTRAN_HIDDEN_ARGS
            arma_fortran( arma_dgemm )( aTransA, aTransB, aM, aN, aK, aAlpha, aA, aLdA, aB, aLdB, aBeta, aC, aLdC, 1, 1 );
#else
            arma_fortran( arma_dgemm )( aTransA, aTransB, aM, aN, aK, aAlpha, aA, aLdA, aB, aLdB, aBeta, aC, aLdC );
#endif
        }
    }

    //------------------------------------------------------------------------------

    template<>
    inline void
    gemv< double >(
            const char*     aTransA,
            const blas_int* aM,
            const blas_int* aN,
            const double*   aAlpha,
            const double*   aA,
            const blas_int* aLdA,
            const double*   aX,
            const blas_int* aIncX,
            const double*   aBeta,
            double*         aY,
            const blas_int* aIncY )
    {
        const bool tTransA = *aTransA != 'N';

        if ( *aIncX == 1 && *aIncY == 1 && moris::small_products::use_loops_for_matrix_vector_product( tTransA, *aM, *aN ) )
        {
            moris::small_products::matrix_vector_product( tTransA, *aM, *aN, *aAlpha, aA, *aLdA, aX, *aBeta, aY );
        }
        else
        {
#ifdef ARMA_USE_FORTRAN_HIDDEN_ARGS
            arma_fortran( arma_dgemv )( aTransA, aM, aN, aAlpha, aA, aLdA, aX, aIncX, aBeta, aY, aIncY, 1 );
#else
            arma_fortran( arma_dgemv )( aTransA, aM, aN, aAlpha, aA, aLdA, aX, aIncX, aBeta, aY, aIncY );
#endif
        }
    }
}    // namespace arma::blas

#endif

#endif /* PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SMALL_PRODUCTS_ARMA_HPP_ */
