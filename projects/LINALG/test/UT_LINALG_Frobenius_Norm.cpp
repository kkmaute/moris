/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 */
#include "catch.hpp"
#include "fn_frobenius_norm.hpp"
#include <cmath>
#include <limits>

namespace moris
{
    // Test the public norm against known values and numerical edge cases.
    TEST_CASE( "LINALG Frobenius norm handles extreme and nonfinite entries", "[linalgebra],[Frobenius_Norm]" )
    {
        // Rectangular data distinguish the Frobenius norm from the spectral norm.
        const Matrix< DDRMat > tMatrix = { { 3.0, 0.0, 0.0 }, { 0.0, 4.0, 0.0 } };
        CHECK( frobenius_norm( tMatrix ) == Approx( 5.0 ) );
        const Matrix< DDRMat > tVector = { { 3.0 }, { 4.0 } };
        CHECK( frobenius_norm( tVector ) == Approx( 5.0 ) );
        for ( real tScale : { 1e-200, 1e200 } )
        {
            CHECK( frobenius_norm( Matrix< DDRMat >( tScale * tMatrix ) ) / tScale == Approx( 5.0 ) );
        }

        // A reciprocal of a subnormal scale would overflow, even though this
        // norm is representable. Exact equality prevents an absolute tolerance from accepting zero.
        const real tTiny = std::numeric_limits< real >::denorm_min();
        CHECK( frobenius_norm( Matrix< DDRMat >{ { tTiny } } ) == tTiny );

        const Matrix< DDRMat > tEmpty;
        CHECK( frobenius_norm( tEmpty ) == 0.0 );

        const Matrix< DDRMat > tZero( 2, 3, 0.0 );
        CHECK( frobenius_norm( tZero ) == 0.0 );

        // Callers must explicitly reject infinite norms before comparing errors
        // with scaled tolerances; infinity <= infinity would otherwise pass.
        for ( real tValue : { std::numeric_limits< real >::infinity(), std::numeric_limits< real >::quiet_NaN() } )
        {
            const Matrix< DDRMat > tNonfinite = { { tValue } };
            CHECK( std::isinf( frobenius_norm( tNonfinite ) ) );
        }
    }
}    // namespace moris
