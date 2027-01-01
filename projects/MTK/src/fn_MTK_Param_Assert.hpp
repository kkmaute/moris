/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_MTK_Param_Assert.hpp
 *
 */

#ifndef MORIS_CL_MTK_PARAM_ASSERT_HPP_
#define MORIS_CL_MTK_PARAM_ASSERT_HPP_

#include "cl_Matrix.hpp"    // moris::Matrix, DDRMat  (LINALG)
#include "fn_assert.hpp"    // MORIS_ASSERT           (MRS/ASR)

namespace moris::mtk
{
    /**
     * @brief Checks that the parametric coordinates lie within a line, quad or hex, i.e. in [-1, 1]
     *
     * @param aParam parametric coordinates of a point. size: <parametric dimension> x 1
     * @param aContext Error message printing message to determine where the check occurred
     */
    static void
    assert_param_in_bounds_box(
            const Matrix< DDRMat >& aParam,
            const char*             aContext )
    {
#ifdef MORIS_HAVE_DEBUG
        for ( uint iDim = 0; iDim < aParam.n_rows(); iDim++ )
        {
            MORIS_ASSERT(
                    aParam( iDim ) >= -1.0 - 1e-12 && aParam( iDim ) <= 1.0 + 1e-12,
                    "MTK parametric coordinate out of bounds (param[%d]=%e, context=%s)",
                    iDim,
                    aParam( iDim ),
                    aContext );
        }
#endif
    }

    /**
     * @brief Checks that the parametric coordinates lie within a triangle or tetrahedron, i.e. that they are
     * not negative and that their sum does not exceed one
     *
     * @param aParam parametric coordinates of a point. size: <parametric dimension> x 1
     * @param aContext Error message printing message to determine where the check occurred
     */
    static void
    assert_param_in_bounds_simplex(
            const Matrix< DDRMat >& aParam,
            const char*             aContext )
    {
#ifdef MORIS_HAVE_DEBUG
        real tSum = 0.0;
        for ( uint iDim = 0; iDim < aParam.n_rows(); iDim++ )
        {
            MORIS_ASSERT(
                    aParam( iDim ) >= 0.0 - 1e-12 && aParam( iDim ) <= 1.0 + 1e-12,
                    "MTK simplex parametric coordinate out of bounds (param[%d]=%e, context=%s)",
                    iDim,
                    aParam( iDim ),
                    aContext );
            tSum += aParam( iDim );
        }

        MORIS_ASSERT(
                tSum <= 1.0 + 1e-12,
                "MTK simplex parametric coordinates out of bounds (sum=%e, context=%s)",
                tSum,
                aContext );
#endif
    }
}    // namespace moris::mtk

#endif