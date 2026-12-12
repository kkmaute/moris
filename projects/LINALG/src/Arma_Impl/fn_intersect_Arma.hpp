/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_intersect_Arma.hpp
 *
 */

#ifndef PROJECTS_LINALG_SRC_ARMA_IMPL_FN_INTERSECT_ARMA_HPP_
#define PROJECTS_LINALG_SRC_ARMA_IMPL_FN_INTERSECT_ARMA_HPP_

#include "cl_Matrix.hpp"

namespace moris
{
    template< typename ET >
    auto
    intersect(
            const ET& aAmat,
            const ET& aBmat )
            -> decltype( arma::intersect( aAmat, aBmat ) )

    {
        return arma::intersect( aAmat, aBmat );
    }

    //-------------------------------------------------------------------------

    template< typename ET, typename ETT >
    void
    intersect(
            const ET& aAmat,
            const ET& aBmat,
            ET&       aCmat,
            ETT&      aAind,
            ETT&      aBind )
    {
        // create temporary vector of uword
        arma::uvec tAind;
        arma::uvec tBind;

        // call arma function
        arma::intersect( aCmat, tAind, tBind, aAmat, aBmat );

        // store temporary vectors in output vectors
        aAind = arma::conv_to< ETT >::from( tAind );
        aBind = arma::conv_to< ETT >::from( tBind );
    }

    //------------------------------------------------------------------------------
    // Keep the public output interface independent of backend storage ownership.
    // Qualify MORIS forwarding calls because unwrapped Armadillo arguments also
    // participate in argument-dependent lookup of backend overloads.
    template< typename E, typename M, typename I, typename J >
    void intersect( const E& aA, const E& aB, Matrix< M >& aResult, Matrix< I >& aFirst, Matrix< J >& aSecond )
    {
        moris::intersect( aA, aB, aResult.matrix_data(), aFirst.matrix_data(), aSecond.matrix_data() );
    }
}    // namespace moris

#endif /* PROJECTS_LINALG_SRC_ARMA_IMPL_FN_INTERSECT_ARMA_HPP_ */
