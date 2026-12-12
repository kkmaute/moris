/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_eig_sym_Arma.hpp
 *
 */

#ifndef PROJECTS_LINALG_SRC_ARMA_IMPL_FN_EIG_SYM_ARMA_HPP_
#define PROJECTS_LINALG_SRC_ARMA_IMPL_FN_EIG_SYM_ARMA_HPP_

#include "cl_Matrix.hpp"

#include <stdexcept>

namespace moris
{
    template< typename ET1, typename ET2, typename ET3 >
    void
    eig_sym( ET1&      aEigenValues,
            ET2&       aEigenVectors,
            const ET3& aA )
    {
        arma::Col< real > tTmpS;    // Armadillo requires column storage for the eigenvalues.

        if ( !arma::eig_sym( tTmpS, aEigenVectors, aA ) )
        {
            throw std::runtime_error( "eig_sym failed. " );
        }

        aEigenValues = tTmpS;
    }

    //------------------------------------------------------------------------------
    // Keep the public output interface independent of backend storage ownership.
    // Qualify MORIS forwarding calls because unwrapped Armadillo arguments also
    // participate in argument-dependent lookup of backend overloads.
    template< typename V, typename W, typename E >
    void eig_sym( Matrix< V >& aValues, Matrix< W >& aVectors, const E& aA )
    {
        moris::eig_sym( aValues.matrix_data(), aVectors.matrix_data(), aA );
    }
}    // namespace moris

#endif /* PROJECTS_LINALG_SRC_ARMA_IMPL_FN_EIG_SYM_ARMA_HPP_ */
