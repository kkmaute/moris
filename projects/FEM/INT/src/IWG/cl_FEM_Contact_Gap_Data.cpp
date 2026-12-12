/* Copyright (c) 2026 University of Colorado. Licensed under the MIT license. */
#include <cmath>

#include "cl_FEM_Contact_Gap_Data.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "fn_dot.hpp"
#include "fn_eye.hpp"
#include "fn_norm.hpp"
#include "fn_trans.hpp"

namespace moris::fem
{
    void
    GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry(
            Field_Interpolator*    aLeaderFieldInterpolator,
            Geometry_Interpolator* aLeaderIGGI,
            Matrix< DDRMat >&      aLeaderNormal,
            Matrix< DDRMat >&      aLeaderRefNormal,
            Matrix< DDRMat >&      aLeaderdNormaldU,
            Matrix< DDRMat >&      aLeaderdNormal2dU2,
            const bool             aEvaluateLinearization,
            const bool             aEvaluateSecondDerivatives )
    {
        const Matrix< DDRMat >& tLeaderdNXgpdxi = aLeaderIGGI->dNdXi();

        // get IP geometry interpolator for leader
        Geometry_Interpolator*  tLeaderIPGI    = aLeaderFieldInterpolator->get_IG_geometry_interpolator();
        const Matrix< DDRMat >& tLeaderdNUgpdr = tLeaderIPGI->dNdXi();

        // get coordinates (global and parametric) of IG nodes
        const Matrix< DDRMat >& tLeaderIGNodes      = aLeaderIGGI->get_space_coeff();
        const Matrix< DDRMat >& tLeaderIGNodesParam = aLeaderIGGI->get_space_param_coeff();

        // get displacements for leader
        const Matrix< DDRMat >& tLeaderUHat = aLeaderFieldInterpolator->get_coeff();

        // compute derivatives along IG element side
        const Matrix< DDRMat > tLeaderdXgpdxi = trans( tLeaderdNXgpdxi * tLeaderIGNodes );
        const Matrix< DDRMat > tLeaderdRgpdxi = tLeaderdNXgpdxi * tLeaderIGNodesParam;
        const Matrix< DDRMat > tLeaderdUgpdr  = tLeaderdNUgpdr * tLeaderUHat;

        const Matrix< DDRMat > tLeaderdUgpdxi = trans( tLeaderdRgpdxi * tLeaderdUgpdr );

        // compute outwards pointing normal vector at the leader quadrature point
        const Matrix< DDRMat > tRotation          = { { 0, 1 }, { -1, 0 } };    // FIXME: this is only valid for 2D line elements
        const Matrix< DDRMat > tLeaderNormalTilde = tRotation * ( tLeaderdXgpdxi + tLeaderdUgpdxi );

        aLeaderRefNormal = tRotation * tLeaderdXgpdxi;
        aLeaderRefNormal = 1.0 / norm( aLeaderRefNormal ) * aLeaderRefNormal;

        const real tNtildeSquared = dot( tLeaderNormalTilde, tLeaderNormalTilde );
        const real tNtildeOm12    = 1.0 / std::sqrt( tNtildeSquared );

        aLeaderNormal = tNtildeOm12 * tLeaderNormalTilde;

        if ( aEvaluateLinearization )
        {
            // get the space dimension
            const uint tSpaceDim = aLeaderFieldInterpolator->get_space_dim();

            // determine number of IP nodes
            const uint tNumNodes = tLeaderUHat.n_rows();

            // Build the shape-function tangent and normalization derivative
            // only when linearization is requested.
            const Matrix< DDRMat > tLeaderdNUgpdxi = trans( tLeaderdRgpdxi * tLeaderdNUgpdr );
            const real             tNtildeOm32     = std::pow( tNtildeSquared, -1.5 );
            const Matrix< DDRMat > tIdentity       = eye( tSpaceDim, tSpaceDim );

            const Matrix< DDRMat > tPreMultiply =
                    ( tNtildeOm12 * tIdentity - tNtildeOm32 * tLeaderNormalTilde * trans( tLeaderNormalTilde ) ) * tRotation;

            for ( uint in = 0; in < tNumNodes; in++ )
            {
                aLeaderdNormaldU( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } ) =
                        tLeaderdNUgpdxi( in ) * tPreMultiply;
            }

            if ( aEvaluateSecondDerivatives )
            {
                // Hessians are requested separately by contact formulations
                // that need second derivatives of the remapped gap geometry.
                const real tNtilde3Om52 = 3.0 * std::pow( tNtildeSquared, -2.5 );

                // compute second derivative of the normal vector with respect to the leader dofs
                const Matrix< DDRMat > tLeaderNormalAux = trans( tRotation ) * tLeaderNormalTilde;

                uint tCounter = 0;
                for ( uint idim = 0; idim < tSpaceDim; idim++ )
                {
                    for ( uint in = 0; in < tNumNodes; in++ )
                    {
                        for ( uint id = 0; id < tSpaceDim; id++ )
                        {
                            for ( uint jn = 0; jn < tNumNodes; jn++ )
                            {
                                for ( uint jd = 0; jd < tSpaceDim; jd++ )
                                {
                                    aLeaderdNormal2dU2( idim, tCounter ) =
                                            ( tNtilde3Om52 * tLeaderNormalTilde( idim ) * tLeaderNormalAux( jd ) * tLeaderNormalAux( id )    //
                                                    - tNtildeOm32 * ( tRotation( idim, id ) * tLeaderNormalAux( jd )                         //
                                                                      + tRotation( idim, jd ) * tLeaderNormalAux( id )                       //
                                                                      + tLeaderNormalTilde( idim ) * tIdentity( id, jd ) ) )                 //
                                            * tLeaderdNUgpdxi( in ) * tLeaderdNUgpdxi( jn );
                                    tCounter++;
                                }
                            }
                        }
                    }
                    tCounter = 0;
                }
            }
        }
    }

}    // namespace moris::fem
