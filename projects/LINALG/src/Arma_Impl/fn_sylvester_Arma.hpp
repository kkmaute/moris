/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_sylvester_Arma.hpp
 *
 */

#ifndef PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SYLVESTER_ARMA_HPP_
#define PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SYLVESTER_ARMA_HPP_

#include "cl_Matrix.hpp"

namespace moris
{
    /**
     * @brief Solve the Sylvester equation, i.e. A*X + X*B + C = 0, where X is unknown.
     *
     * @param[in] A matrix
     * @param[in] B matrix
     * @param[in] C matrix
     *
     * @return solution of system
     *
     */

    template< typename ET >
    auto
    sylvester(
            ET const & aA,
            ET const & aB,
            ET const & aC )
            -> decltype( arma::syl( aA, aB, aC ) )
    {
        return arma::syl( aA, aB, aC );
    }

    /**
     * @brief Solve the Sylvester equation, i.e. A*X + X*B + C = 0, where X is unknown.
     *
     * @param[out] X matrix
     * @param[in] A matrix
     * @param[in] B matrix
     * @param[in] C matrix
     *
     */

    template< typename ET >
    void
    sylvester(
            ET const & aA,
            ET const & aB,
            ET const & aC,
            ET&        aX )
    {
        arma::syl( aX, aA, aB, aC );
    }

    //------------------------------------------------------------------------------
    // Keep the public output interface independent of backend storage ownership.
    // Qualify MORIS forwarding calls because unwrapped Armadillo arguments also
    // participate in argument-dependent lookup of backend overloads.
    template< typename E, typename M >
    void sylvester( const E& aA, const E& aB, const E& aC, Matrix< M >& aX )
    {
        moris::sylvester( aA, aB, aC, aX.matrix_data() );
    }
}    // namespace moris

#endif /* PROJECTS_LINALG_SRC_ARMA_IMPL_FN_SYLVESTER_ARMA_HPP_ */
