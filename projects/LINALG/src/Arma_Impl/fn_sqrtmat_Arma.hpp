/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_sqrtmat_Arma.hpp
 *
 */

#ifndef PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SQRTMAT_ARMA_HPP_
#define PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SQRTMAT_ARMA_HPP_

#include <algorithm>
#include <complex>

#include "cl_Matrix.hpp"

namespace moris
{
    /**
     * @brief Computes the square root of a matrix such that A = X*X.
     *
     * @param[in] A matrix
     *
     * @return square root of A
     *
     */

    template< typename ET >
    ET
    sqrtmat( ET const & aA )
    {
        using Real = typename ET::pod_type;

        // compute the root once; it is complex if A has negative eigenvalues
        const arma::Mat< std::complex< Real > > tSqrt = arma::sqrtmat( aA );

        // Reject complex roots in all build types. Use the larger norm of A and
        // its root as scale, and include equality such that a zero matrix passes.
        const arma::Mat< Real > tImag  = arma::imag( tSqrt );
        const Real              tScale = std::max( arma::norm( aA, "fro" ), arma::norm( tSqrt, "fro" ) );

        MORIS_ERROR( arma::norm( tImag, "fro" ) <= 1e-12 * tScale,
                "sqrtmat: square root is not real because the matrix has negative eigenvalues; this case is not implemented." );

        return arma::real( tSqrt );
    }

    //------------------------------------------------------------------------------

    /**
     * @brief Computes the square root of a matrix such that A = X*X.
     *
     * @param[in] A matrix
     *
     * @return square root of A
     *
     */

    template< typename ET >
    void
    sqrtmat(
            ET const & aA,
            ET&        aX )
    {
        aX = moris::sqrtmat( aA );
    }

    //------------------------------------------------------------------------------
    // Keep the public output interface independent of backend storage ownership.
    // Qualify MORIS forwarding calls because unwrapped Armadillo arguments also
    // participate in argument-dependent lookup of backend overloads.
    template< typename E, typename M >
    void sqrtmat( const E& aA, Matrix< M >& aX )
    {
        moris::sqrtmat( aA, aX.matrix_data() );
    }
}    // namespace moris

#endif /* PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SQRTMAT_ARMA_HPP_ */
