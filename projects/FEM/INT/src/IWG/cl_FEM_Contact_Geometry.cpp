/* Copyright (c) 2026 University of Colorado. Licensed under the MIT license. */
#include "cl_FEM_Contact_Geometry.hpp"
#include "cl_FEM_Contact_Gap_Data.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "cl_MTK_Ray_Line_Intersection.hpp"
#include "fn_det.hpp"
#include "fn_dot.hpp"
#include "fn_eye.hpp"
#include "fn_inv.hpp"
#include "fn_norm.hpp"
#include "fn_trans.hpp"
#include "fn_vectorize.hpp"
#include <algorithm>
#include <cmath>

namespace moris::fem
{
    namespace
    {
        /**
         * Tangential slip of a contact point over one time increment.
         * Derivatives use node-major dof ordering. Without previous-time
         * interpolators, only the projection is available.
         */
        struct Tangential_Slip
        {
            Matrix< DDRMat > mProjection;
            Matrix< DDRMat > mVelocity;
            Matrix< DDRMat > mdVelocitydu;
            Matrix< DDRMat > mdVelocitydv;
            Matrix< DDRMat > mdVelocityduprev;
            Matrix< DDRMat > mdVelocitydvprev;
            Matrix< DDRMat > mFollowerPreviousDisplacements;
            Matrix< DDRMat > mFollowerPreviousdDisplacementsdu;
            Matrix< DDRMat > mFollowerPreviousdDisplacementsdv;
        };

        //------------------------------------------------------------------------------

        /**
         * Expand scalar shape functions to a (space dim x number of dofs)
         * interpolation matrix with node-major dof ordering.
         */
        Matrix< DDRMat > expand_shape_functions(
                const Matrix< DDRMat >& aShapeFunctions,
                const uint              aSpaceDim )
        {
            const uint       tNumNodes = aShapeFunctions.numel();
            Matrix< DDRMat > tExpanded( aSpaceDim, tNumNodes * aSpaceDim, 0.0 );

            for ( uint iNode = 0; iNode < tNumNodes; iNode++ )
            {
                for ( uint iDim = 0; iDim < aSpaceDim; iDim++ )
                {
                    tExpanded( iDim, iNode * aSpaceDim + iDim ) = aShapeFunctions( iNode );
                }
            }

            return tExpanded;
        }

        //------------------------------------------------------------------------------

        /**
         * Compute the slip P * ( x_prev + g * n_prev - y_prev ) for 2D and 3D,
         * where P = I - n * n^T, and x_prev and y_prev are the previous positions
         * of the material points that are in contact in the current configuration.
         */
        Tangential_Slip compute_tangential_slip(
                const Vector< MSI::Dof_Type >& aDisplDofTypes,
                Field_Interpolator_Manager*    aLeaderPreviousFieldInterpolatorManager,
                Field_Interpolator_Manager*    aFollowerPreviousFieldInterpolatorManager,
                Geometry_Interpolator*         aLeaderIGGI,
                Geometry_Interpolator*         aFollowerIGGI,
                const Matrix< DDRMat >&        aFollowerParamPoint,
                const Matrix< DDRMat >&        aFollowerdNVgpdq,
                const real                     aGap,
                const Matrix< DDRMat >&        aLeaderNormal,
                const Matrix< DDRMat >&        aLeaderdNormaldU,
                const Matrix< DDRMat >&        adGapdu,
                const Matrix< DDRMat >&        adGapdv,
                const Matrix< DDRMat >&        adEtadu,
                const Matrix< DDRMat >&        adEtadv,
                const Matrix< DDRMat >&        aFollowerShapeFunctiondu,
                const Matrix< DDRMat >&        aFollowerShapeFunctiondv )
        {
            const uint tSpaceDim = aLeaderNormal.numel();
            const uint tNumDofs  = aLeaderdNormaldU.n_cols();

            Tangential_Slip tSlip;

            tSlip.mProjection = eye( tSpaceDim, tSpaceDim ) - aLeaderNormal * trans( aLeaderNormal );

            if ( aLeaderPreviousFieldInterpolatorManager == nullptr || aFollowerPreviousFieldInterpolatorManager == nullptr )
            {
                return tSlip;
            }

            Field_Interpolator* tLeaderPreviousFI =
                    aLeaderPreviousFieldInterpolatorManager->get_field_interpolators_for_type( aDisplDofTypes( 0 ) );
            Field_Interpolator* tFollowerPreviousFI =
                    aFollowerPreviousFieldInterpolatorManager->get_field_interpolators_for_type( aDisplDofTypes( 0 ) );

            aFollowerPreviousFieldInterpolatorManager->set_space_time_from_local_IG_point( aFollowerParamPoint );

            tSlip.mFollowerPreviousDisplacements = tFollowerPreviousFI->val();

            // Note: the dof ordering differs from the one of the field interpolator's N()
            const Matrix< DDRMat > tLeaderPreviousN =
                    expand_shape_functions( tLeaderPreviousFI->get_IG_geometry_interpolator()->NXi(), tSpaceDim );
            const Matrix< DDRMat > tFollowerPreviousN =
                    expand_shape_functions( tFollowerPreviousFI->get_IG_geometry_interpolator()->NXi(), tSpaceDim );

            // normal in the previous configuration
            Matrix< DDRMat > tPreviousNormal;
            Matrix< DDRMat > tPreviousRefNormal;
            Matrix< DDRMat > tPreviousdNormaldU( tSpaceDim, tNumDofs );
            Matrix< DDRMat > tPreviousdNormal2dU2;

            if ( tSpaceDim == 3 )
            {
                GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry_3d(
                        tLeaderPreviousFI,
                        aLeaderIGGI,
                        tPreviousNormal,
                        tPreviousRefNormal,
                        tPreviousdNormaldU,
                        tPreviousdNormal2dU2,
                        true,
                        false );
            }
            else
            {
                GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry(
                        tLeaderPreviousFI,
                        aLeaderIGGI,
                        tPreviousNormal,
                        tPreviousRefNormal,
                        tPreviousdNormaldU,
                        tPreviousdNormal2dU2,
                        true,
                        false );
            }

            const Matrix< DDRMat > tVector = trans( aLeaderIGGI->valx() - aFollowerIGGI->valx() )
                                           + tLeaderPreviousFI->val() - tSlip.mFollowerPreviousDisplacements
                                           + aGap * tPreviousNormal;

            tSlip.mVelocity = tSlip.mProjection * tVector;

            // change of the previous follower position as the contact point moves along the facet
            const Matrix< DDRMat >& tFollowerPreviousUHat = tFollowerPreviousFI->get_coeff();
            const Matrix< DDRMat >  tFollowerdQgpdeta     = aFollowerIGGI->dNdXi() * aFollowerIGGI->get_space_param_coeff();
            const Matrix< DDRMat >  tPreviousTangents =
                    trans( aFollowerIGGI->dNdXi() * aFollowerIGGI->get_space_coeff() )
                    + trans( tFollowerdQgpdeta * aFollowerdNVgpdq * tFollowerPreviousUHat );

            // derivative of the projection multiplied with the slip vector
            const Matrix< DDRMat > tdProjectiondu = -dot( tVector, aLeaderNormal ) * aLeaderdNormaldU
                                                  - aLeaderNormal * trans( tVector ) * aLeaderdNormaldU;

            tSlip.mdVelocitydu = tdProjectiondu
                               + tSlip.mProjection * ( tPreviousNormal * adGapdu - tPreviousTangents * adEtadu );
            tSlip.mdVelocitydv     = tSlip.mProjection * ( tPreviousNormal * adGapdv - tPreviousTangents * adEtadv );
            tSlip.mdVelocityduprev = tSlip.mProjection * ( tLeaderPreviousN + aGap * tPreviousdNormaldU );
            tSlip.mdVelocitydvprev = -1.0 * tSlip.mProjection * tFollowerPreviousN;

            tSlip.mFollowerPreviousdDisplacementsdu = trans( tFollowerPreviousUHat ) * aFollowerShapeFunctiondu;
            tSlip.mFollowerPreviousdDisplacementsdv = trans( tFollowerPreviousUHat ) * aFollowerShapeFunctiondv;

            return tSlip;
        }
    }    // namespace

    //------------------------------------------------------------------------------

    Matrix< DDRMat > Contact_Geometry::remap_nonconformal_rays_undeformed_geometry(
            Field_Interpolator_Manager* aLeaderFieldInterpolatorManager,
            Field_Interpolator_Manager* aFollowerFieldInterpolatorManager )
    {
        // get geometry interpolator for leader and follower IG elements
        Geometry_Interpolator* tLeaderIGGI   = aLeaderFieldInterpolatorManager->get_IG_geometry_interpolator();
        Geometry_Interpolator* tFollowerIGGI = aFollowerFieldInterpolatorManager->get_IG_geometry_interpolator();

        // get the integration point location
        const Matrix< DDRMat >& tIGPoint = tLeaderIGGI->valx();

        // get the normal vector at the integration point
        const Matrix< DDRMat >& tNormal = tLeaderIGGI->get_normal();

        // Get the nodes of the follower element
        const Matrix< DDRMat >& tFollowerCoordinates = tFollowerIGGI->get_space_coeff();

        // check that we are dealing with line elements
        MORIS_ASSERT( tFollowerCoordinates.n_cols() == 2 && tNormal.n_rows() == 2,
                "Contact_Geometry::remap_nonconformal_rays - Nonconformal FD scheme is only implemented for line elements." );

        // Perform the mapping
        mtk::Ray_Line_Intersection tRLI( tFollowerCoordinates.n_cols() );
        tRLI.set_ray_origin( trans( tIGPoint ) );
        tRLI.set_ray_direction( tNormal );
        tRLI.set_target_origin( trans( tFollowerCoordinates.get_row( 0 ) ) );
        tRLI.set_target_span( trans( tFollowerCoordinates.get_row( 1 ) - tFollowerCoordinates.get_row( 0 ) ) );
        tRLI.perform_raytracing();

        Matrix< DDRMat > tFollowerSpaceTime;
        tLeaderIGGI->get_space_time( tFollowerSpaceTime );    // use leader as follower may not be initialized

        if ( tRLI.has_intersection() )
        {
            tFollowerSpaceTime( 0 ) = tRLI.get_intersection_parametric()( 0 );

            // set the space time coordinates of the follower side
            aFollowerFieldInterpolatorManager->set_space_time_from_local_IG_point( tFollowerSpaceTime );
        }
        else
        {
            tFollowerSpaceTime( 0 ) = -1.0;    // set to -1 if no intersection found
        }

        return tFollowerSpaceTime;
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > Contact_Geometry::remap_nonconformal_rays(
            const bool                     aUseDeformedGeometryForGap,
            const Vector< MSI::Dof_Type >& aDisplDofTypes,
            Field_Interpolator_Manager*    aLeaderFieldInterpolatorManager,
            Field_Interpolator_Manager*    aFollowerFieldInterpolatorManager,
            Field_Interpolator_Manager*    aLeaderPreviousFieldInterpolatorManager,
            Field_Interpolator_Manager*    aFollowerPreviousFieldInterpolatorManager,
            std::unique_ptr< GapData >&    aGapData,
            bool                           aEvaluateSecondDerivatives )
    {
        if ( aUseDeformedGeometryForGap )
        {
            return Contact_Geometry::remap_nonconformal_rays_deformed_geometry(
                    aDisplDofTypes,
                    aLeaderFieldInterpolatorManager,
                    aFollowerFieldInterpolatorManager,
                    aLeaderPreviousFieldInterpolatorManager,
                    aFollowerPreviousFieldInterpolatorManager,
                    aGapData,
                    aEvaluateSecondDerivatives );
        }
        else
        {
            return Contact_Geometry::remap_nonconformal_rays_undeformed_geometry(
                    aLeaderFieldInterpolatorManager,
                    aFollowerFieldInterpolatorManager );
        }
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > Contact_Geometry::remap_nonconformal_rays_deformed_geometry(
            const Vector< MSI::Dof_Type >& aDisplDofTypes,
            Field_Interpolator_Manager*    aLeaderFieldInterpolatorManager,
            Field_Interpolator_Manager*    aFollowerFieldInterpolatorManager,
            Field_Interpolator_Manager*    aLeaderPreviousFieldInterpolatorManager,
            Field_Interpolator_Manager*    aFollowerPreviousFieldInterpolatorManager,
            std::unique_ptr< GapData >&    aGapData,
            bool                           aEvaluateSecondDerivatives )
    {
        Field_Interpolator* tLeaderFieldInterpolator =
                aLeaderFieldInterpolatorManager->get_field_interpolators_for_type( aDisplDofTypes( 0 ) );
        Field_Interpolator* tFollowerFieldInterpolator =
                aFollowerFieldInterpolatorManager->get_field_interpolators_for_type( aDisplDofTypes( 0 ) );

        // get the space dimension
        uint const tSpaceDim     = tLeaderFieldInterpolator->get_space_dim();
        uint const tNumTimeBases = tLeaderFieldInterpolator->get_number_of_time_bases();

        // Facets in 3D are triangles, which have their own remapping.
        if ( tSpaceDim == 3 )
        {
            return remap_nonconformal_rays_3d(
                    aDisplDofTypes,
                    aLeaderFieldInterpolatorManager,
                    aFollowerFieldInterpolatorManager,
                    aLeaderPreviousFieldInterpolatorManager,
                    aFollowerPreviousFieldInterpolatorManager,
                    aGapData,
                    aEvaluateSecondDerivatives );
        }

        // create GapData pointer
        if ( aGapData == nullptr )
        {
            aGapData = std::make_unique< GapData >();
        }

        // check if the gap data need to be evaluated
        if ( !aGapData->mEval
                && ( !aEvaluateSecondDerivatives || aGapData->mHasSecondOrderDerivatives
                        || std::abs( aGapData->mEta( 0 ) ) > 1.0 ) )
        {
            Matrix< DDRMat > tFollowerParamPoint( tSpaceDim, 1, 0.0 );
            tFollowerParamPoint( { 0, tSpaceDim - 2 }, { 0, 0 } ) = aGapData->mEta.matrix_data();
            return tFollowerParamPoint;
        }

        // An upgrade starts from the converged intersection of this same point.
        // Geometry edits must set mEval, so a cached root is never reused after an edit.
        const bool tUpgradeCachedRay = !aGapData->mEval;

        // Mark all orders invalid during evaluation. Full requests reuse their
        // allocated Hessian storage; first-order requests and failed rays clear it.
        aGapData->mEval                      = true;
        aGapData->mHasSecondOrderDerivatives = false;

        // check that we are dealing with line elements
        MORIS_ERROR( tSpaceDim == 2,
                "Contact_Geometry::remap_nonconformal_rays - only implemented for line elements." );
        MORIS_ERROR( tNumTimeBases == 1,
                "Contact_Geometry::remap_nonconformal_rays - only implemented for constant time slabs." );

        // get IG geometry interpolator for leader and follower
        Geometry_Interpolator* tLeaderIGGI   = aLeaderFieldInterpolatorManager->get_IG_geometry_interpolator();
        Geometry_Interpolator* tFollowerIGGI = aFollowerFieldInterpolatorManager->get_IG_geometry_interpolator();

        // get coordinates (global and parametric) of IG nodes
        // const Matrix< DDRMat >& tLeaderIGNodes   = tLeaderIGGI->get_space_coeff();
        const Matrix< DDRMat >& tFollowerIGNodes = tFollowerIGGI->get_space_coeff();

        // const Matrix< DDRMat >& tLeaderIGNodesParam   = tLeaderIGGI->get_space_param_coeff();
        const Matrix< DDRMat >& tFollowerIGNodesParam = tFollowerIGGI->get_space_param_coeff();

        // get IP geometry interpolator for leader and follower
        Geometry_Interpolator* tLeaderIPGI   = tLeaderFieldInterpolator->get_IG_geometry_interpolator();
        Geometry_Interpolator* tFollowerIPGI = tFollowerFieldInterpolator->get_IG_geometry_interpolator();

        // get displacements for leader and follower
        const Matrix< DDRMat >& tLeaderUHat   = tLeaderFieldInterpolator->get_coeff();    // degrees of freedom at leader IG nodes (displacements)
        const Matrix< DDRMat >& tFollowerUHat = tFollowerFieldInterpolator->get_coeff();

        // determine number of IP nodes and dofs (assume same for leader and follower)
        const uint tNumNodes = tLeaderUHat.n_rows();
        const uint tNumDofs  = tLeaderUHat.numel();

        MORIS_ASSERT( tNumDofs == tNumNodes * tSpaceDim,
                "Contact_Geometry::remap_nonconformal_rays - Number of dofs does not match number of nodes." );

        // get geometry and displacements for leader quadrature point
        const Matrix< DDRMat >& tLeaderXgp = tLeaderIGGI->valx();
        // const Matrix< DDRMat >& tLeaderNXgp     = tLeaderIGGI->NXi();
        // const Matrix< DDRMat >& tLeaderdNXgpdxi = tLeaderIGGI->dNdXi();

        const Matrix< DDRMat >& tLeaderUgp  = tLeaderFieldInterpolator->val();
        const Matrix< DDRMat >& tLeaderNUgp = tLeaderIPGI->NXi();
        // const Matrix< DDRMat >& tLeaderdNUgpdr = tLeaderIPGI->dNdXi();

        // compute normal vector and its derivatives
        Matrix< DDRMat > tLeaderNormal;
        Matrix< DDRMat > tLeaderdNormaldU( tSpaceDim, tNumDofs );
        Matrix< DDRMat > tLeaderdNormal2dU2;
        if ( aEvaluateSecondDerivatives )
        {
            tLeaderdNormal2dU2.set_size( tSpaceDim, tNumDofs * tNumDofs );
        }
        Matrix< DDRMat > tLeaderRefNormal;

        GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry(
                tLeaderFieldInterpolator,
                tLeaderIGGI,
                tLeaderNormal,
                tLeaderRefNormal,
                tLeaderdNormaldU,
                tLeaderdNormal2dU2,
                true,
                aEvaluateSecondDerivatives );

        // compute ray intersection with follower element
        Matrix< DDRMat > tSolRay( tSpaceDim, 1, 0.0 );        // FIXME: only implemented for constant time slabs
        Matrix< DDRMat > tSolRayPrev( tSpaceDim, 1, 1.0 );    // FIXME: only implemented for constant time slabs
        Matrix< DDRMat > tJacRayInv;

        if ( tUpgradeCachedRay )
        {
            tSolRay( 0 )                              = aGapData->mGap;
            tSolRay( { 1, tSpaceDim - 1 }, { 0, 0 } ) = aGapData->mEta.matrix_data();
        }

        Matrix< DDRMat > tFollowerParamPoint( tSpaceDim, 1, 0.0 );

        real       tRayResRefNorm      = 0.0;
        real       tRayResAbsNormTol   = 0.0;
        const real tRayResRefNormTol   = 1e-10;
        const real tRayResAbsTolFactor = 1e-12;
        const real tStagnationNormTol  = 1e-12;
        const real tSingularityTol     = 1e-12;
        const uint tMaxNewtonSteps     = 100;
        bool       tNewtonConverged    = false;

        for ( uint inew = 0; inew < tMaxNewtonSteps; inew++ )
        {
            // clip eta to be between -1 and 1
            tSolRay( 1 ) = std::min( 1.0, std::max( -1.0, tSolRay( 1 ) ) );    // FIXME: only works in 2D

            // set local parameter point for follower
            tFollowerParamPoint( { 0, tSpaceDim - 2 }, { 0, 0 } ) = tSolRay( { 1, tSpaceDim - 1 }, { 0, 0 } );

            aFollowerFieldInterpolatorManager->set_space_time_from_local_IG_point( tFollowerParamPoint );

            // get geometry and displacements for follower quadrature point
            const Matrix< DDRMat >& tFollowerYgp     = tFollowerIGGI->valx();
            const Matrix< DDRMat >& tFollowerVgp     = tFollowerFieldInterpolator->val();
            const Matrix< DDRMat >& tFollowerdNVgpdq = tFollowerIPGI->dNdXi();

            const Matrix< DDRMat >& tFollowerdNYgpdeta = tFollowerIGGI->dNdXi();
            Matrix< DDRMat >        tFollowerdYgpdeta  = trans( tFollowerdNYgpdeta * tFollowerIGNodes );
            // xxxx Matrix< DDRMat > tFollowerQgp      = tFollowerNYgp * tFollowerIGNodesParam;
            Matrix< DDRMat > tFollowerdQgpdeta = tFollowerdNYgpdeta * tFollowerIGNodesParam;
            Matrix< DDRMat > tFollowerdVgpdq   = tFollowerdNVgpdq * tFollowerUHat;

            Matrix< DDRMat > tFollowerdVgpdeta = trans( tFollowerdQgpdeta * tFollowerdVgpdq );
            // xxxx Matrix< DDRMat > tFollowerdNVgpdeta = trans( tFollowerdQgpdeta * tFollowerdNVgpdq );

            // compute the residual
            Matrix< DDRMat > tResRay =
                    trans( tLeaderXgp - tFollowerYgp ) + tLeaderUgp - tFollowerVgp + tSolRay( 0 ) * tLeaderNormal;

            // Fix the residual scale at the initial ray iterate. The reference
            // line spans [-1,1], so twice the deformed tangent norm gives a
            // characteristic face length (the exact length for a straight face).
            // Scaling the absolute tolerance by this length preserves units.
            const real tResRayNorm    = norm( tResRay );
            const real tTangentLength = norm( tFollowerdYgpdeta + tFollowerdVgpdeta );
            if ( inew == 0 )
            {
                tRayResRefNorm    = tResRayNorm;
                tRayResAbsNormTol = tRayResAbsTolFactor * 2.0 * tTangentLength;
            }

            // compute jacobian and its inverse
            Matrix< DDRMat > tJacRay( tSpaceDim, tSpaceDim );
            tJacRay( { 0, tSpaceDim - 1 }, { 0, 0 } )             = tLeaderNormal.matrix_data();
            tJacRay( { 0, tSpaceDim - 1 }, { 1, tSpaceDim - 1 } ) = -tFollowerdVgpdeta - tFollowerdYgpdeta;

            // The determinant scales with the tangent length. Relative to it, the check only
            // depends on the angle between ray and face, and must exceed the roundoff.
            if ( std::abs( det( tJacRay ) ) <= tSingularityTol * tTangentLength )
            {
                break;
            }

            // compute inverse of jacobian
            tJacRayInv = inv( tJacRay );

            // Accept exact and near-zero residuals before testing stagnation.
            // Keep this after inversion: gap derivatives need the inverse even
            // when the initial ray iterate already solves the intersection.
            if ( tResRayNorm <= std::max( tRayResRefNormTol * tRayResRefNorm, tRayResAbsNormTol ) )
            {
                // MORIS_LOG_INFO( "Remap - Newton converged in %d steps.\n", inew + 1 );
                tNewtonConverged = true;
                break;
            }

            // check for stagnation - stagnation is not considered convergence
            if ( norm( tSolRay - tSolRayPrev ) < tStagnationNormTol )
            {
                // xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
                //                 fprintf( stdout, "inew = %i, gap = %e, eta = %e, Resnorm = %e\n", inew, tSolRay( 0 ), tSolRay( 1 ), norm( tResRay ) );
                // xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
                break;
            }
            tSolRayPrev = tSolRay;

            // update solution
            tSolRay -= tJacRayInv * tResRay;
        }

        bool tPlotRays = false;

        // check if Newton converged
        if ( !tNewtonConverged )
        {
            aGapData->clear_second_order_derivatives();

            // set eta to outside bounds
            aGapData->mEta.set_size( tSpaceDim - 1, 1, -2.0 );

            // Cache the failed mapping until the next geometry invalidation.
            aGapData->mEval = false;

            // return a point with eta set to -2.0
            tFollowerParamPoint( { 0, tSpaceDim - 2 }, { 0, 0 } ).fill( -2.0 );

            // xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            if ( tPlotRays )
            {
                sint             tNiter        = (sint)gLogger.get_iteration( "NonLinearAlgorithm", "Newton", "Solve", true );
                Matrix< DDRMat > tRayCastPoint = trans( tLeaderXgp ) + tLeaderUgp;
                Matrix< DDRMat > tTgtPoint     = tRayCastPoint + tSolRay( 0 ) * tLeaderNormal;

                fprintf( stdout, "Niter = %d NotConverged %e  %e  %e  %e\n",    //
                        tNiter,
                        tRayCastPoint( 0 ),
                        tRayCastPoint( 1 ),
                        tTgtPoint( 0 ),
                        tTgtPoint( 1 ) );
            }
            // xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

            return tFollowerParamPoint;
        }

        // xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
        if ( tPlotRays )
        {
            sint             tNiter        = (sint)gLogger.get_iteration( "NonLinearAlgorithm", "Newton", "Solve", true );
            Matrix< DDRMat > tRayCastPoint = trans( tLeaderXgp ) + tLeaderUgp;
            Matrix< DDRMat > tTgtPoint     = tRayCastPoint + tSolRay( 0 ) * tLeaderNormal;

            fprintf( stdout, "Niter = %d Converged %e  %e  %e  %e\n",    //
                    tNiter,
                    tRayCastPoint( 0 ),
                    tRayCastPoint( 1 ),
                    tTgtPoint( 0 ),
                    tTgtPoint( 1 ) );
        }
        // xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

        MORIS_ASSERT( tNewtonConverged, "Contact_Geometry::remap_nonconformal_rays - Newton did not converge." );

        // check if valid intersection was found
        MORIS_ASSERT( tSolRay( 1 ) >= -1.0 && tSolRay( 1 ) <= 1.0,
                "Contact_Geometry::remap_nonconformal_rays - No valid intersection found (eta(0) out side bounds)." );

        if ( tSpaceDim == 3 )
        {
            MORIS_ASSERT( tSolRay( 2 ) >= -1.0 && tSolRay( 2 ) <= 1.0,
                    "Contact_Geometry::remap_nonconformal_rays - No valid intersection found (eta(1) out side bounds)." );
        }

        // store solution of ray intersection
        const real             tGap = tSolRay( 0 );
        const Matrix< DDRMat > tEta = tSolRay( { 1, tSpaceDim - 1 } );

        const Matrix< DDRMat > tGapVector = tGap * tLeaderNormal;

        // First-order mapping data is also needed by residual assembly.
        const Matrix< DDRMat >& tFollowerNVgp      = tFollowerIPGI->NXi();
        const Matrix< DDRMat >& tFollowerVgp       = tFollowerFieldInterpolator->val();
        const Matrix< DDRMat >& tFollowerdNVgpdq   = tFollowerIPGI->dNdXi();
        const Matrix< DDRMat >  tFollowerdQgpdeta  = tFollowerIGGI->dNdXi() * tFollowerIGNodesParam;
        const Matrix< DDRMat >  tFollowerdYgpdeta  = trans( tFollowerIGGI->dNdXi() * tFollowerIGNodes );
        const Matrix< DDRMat >  tFollowerdNVgpdeta = trans( tFollowerdQgpdeta * tFollowerdNVgpdq );
        const Matrix< DDRMat >  tIdentity          = eye( tSpaceDim, tSpaceDim );
        Matrix< DDRMat >        tFollowerdResRaydv( tSpaceDim, tNumDofs );
        Matrix< DDRMat >        tLeaderdResRaydu( tSpaceDim, tNumDofs );
        for ( uint in = 0; in < tNumNodes; ++in )
        {
            tFollowerdResRaydv( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } ) = tFollowerNVgp( in ) * tIdentity;
            tLeaderdResRaydu( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } ) =
                    -tLeaderNUgp( in ) * tIdentity
                    - tGap * tLeaderdNormaldU( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } );
        }

        const Matrix< DDRMat > tdSolRaydv = tJacRayInv * tFollowerdResRaydv;
        const Matrix< DDRMat > tdSolRaydu = tJacRayInv * tLeaderdResRaydu;
        const Matrix< DDRMat > tdGapdv    = tdSolRaydv.get_row( 0 );
        const Matrix< DDRMat > tdGapdu    = tdSolRaydu.get_row( 0 );
        const Matrix< DDRMat > tdEtadv    = tdSolRaydv( { 1, tSpaceDim - 1 }, { 0, tNumDofs - 1 } );
        const Matrix< DDRMat > tdEtadu    = tdSolRaydu( { 1, tSpaceDim - 1 }, { 0, tNumDofs - 1 } );
        const Matrix< DDRMat > tdGapvecdu = tGap * tLeaderdNormaldU + tLeaderNormal * tdGapdu;
        const Matrix< DDRMat > tdGapvecdv = tLeaderNormal * tdGapdv;

        aGapData->set_matrix_sizes( tSpaceDim, tNumDofs, tNumNodes, aEvaluateSecondDerivatives );

        // Only the Mlika Jacobian and explicit second-order clients need these
        // DOF-pair loops, quadratic buffers, and second geometry derivatives.
        if ( aEvaluateSecondDerivatives )
        {
            // get global coordinates of  follower IP nodes
            const Matrix< DDRMat >& tFollowerIPNodes = tFollowerIPGI->get_space_coeff();

            // get geometry and displacements for follower quadrature point
            // Note: the follower parameter point was already set within Newton loop
            const Matrix< DDRMat >& tFollowerdNYgp2deta2 = tFollowerIGGI->d2NdXi2();

            const Matrix< DDRMat >& tFollowerdNVgp2dq2 = tFollowerIPGI->d2NdXi2();

            const Matrix< DDRMat > tFollowerdYgpdq   = tFollowerdNVgpdq * tFollowerIPNodes;
            const Matrix< DDRMat > tFollowerdYgp2dq2 = tFollowerdNVgp2dq2 * tFollowerIPNodes;

            const Matrix< DDRMat > tFollowerdQgp2deta2 = tFollowerdNYgp2deta2 * tFollowerIGNodesParam;
            const Matrix< DDRMat > tFollowerdVgpdq     = tFollowerdNVgpdq * tFollowerUHat;
            const Matrix< DDRMat > tFollowerdVgp2dq2   = tFollowerdNVgp2dq2 * tFollowerUHat;


            // Define matrix to convert 2nd derivative matrix to vector
            // FIXME: this is only valid for 2D line elements
            const Matrix< DDRMat > tExtractMat = { { 1, 0, 0 }, { 0, 0, 1 }, { 0, 0, 1 }, { 0, 1, 0 } };

            // compute second derivative of follower velocity with respect to local coordinate on follower side
            const Matrix< DDRMat > tFollowerdVgp2deta2 =
                    trans( tExtractMat * ( tFollowerdYgp2dq2 + tFollowerdVgp2dq2 ) )         //
                            * vectorize( trans( tFollowerdQgpdeta ) * tFollowerdQgpdeta )    //
                    + trans( tFollowerdQgp2deta2 * ( tFollowerdYgpdq + tFollowerdVgpdq ) );

            Matrix< DDRMat > tFollowerdResRay2detadv( tSpaceDim, tNumDofs );
            for ( uint in = 0; in < tNumNodes; ++in )
            {
                tFollowerdResRay2detadv( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } ) =
                        tFollowerdNVgpdeta( in ) * tIdentity;
            }

            // compute the second derivatives of gap and eta wrt follower displacement dofs
            Matrix< DDRMat > tdGap2dv2( tNumDofs, tNumDofs );
            Matrix< DDRMat > tdEta2dv2( tNumDofs, tNumDofs );

            for ( uint idof = 0; idof < tNumDofs; idof++ )
            {
                for ( uint jdof = 0; jdof < tNumDofs; jdof++ )
                {
                    Matrix< DDRMat > tdSolRay2dv2 =
                            tJacRayInv * ( tdEtadv( 0, idof ) * tFollowerdResRay2detadv.get_column( jdof ) +    //
                                           tdEtadv( 0, jdof ) * tFollowerdResRay2detadv.get_column( idof ) +    //
                                           tFollowerdVgp2deta2 * tdEtadv( 0, idof ) * tdEtadv( 0, jdof ) );

                    tdGap2dv2( idof, jdof ) = tdSolRay2dv2( 0 );
                    tdEta2dv2( idof, jdof ) = tdSolRay2dv2( 1 );    // FIXME: this is only valid for 2D line elements
                }
            }

            // compute the second derivatives of gap and eta wrt leader displacement dofs
            Matrix< DDRMat > tdGap2du2( tNumDofs, tNumDofs );
            Matrix< DDRMat > tdEta2du2( tNumDofs, tNumDofs );
            Matrix< DDRMat > tdGap2duv( tNumDofs, tNumDofs );
            Matrix< DDRMat > tdEta2duv( tNumDofs, tNumDofs );

            for ( uint idof = 0; idof < tNumDofs; idof++ )
            {
                for ( uint jdof = 0; jdof < tNumDofs; jdof++ )
                {
                    Matrix< DDRMat > tdSolRay2du2 =
                            tJacRayInv * ( -tGap * tLeaderdNormal2dU2.get_column( idof * tNumDofs + jdof )    //
                                           - tLeaderdNormaldU.get_column( idof ) * tdGapdu( jdof )            //
                                           - tLeaderdNormaldU.get_column( jdof ) * tdGapdu( idof )            //
                                           + tFollowerdVgp2deta2 * tdEtadu( 0, idof ) * tdEtadu( 0, jdof ) );

                    tdGap2du2( idof, jdof ) = tdSolRay2du2( 0 );
                    tdEta2du2( idof, jdof ) = tdSolRay2du2( 1 );    // FIXME: this is only valid for 2D line elements

                    tdSolRay2du2 = tJacRayInv * ( -tLeaderdNormaldU.get_column( idof ) * tdGapdv( jdof )               //
                                                  + tFollowerdResRay2detadv.get_column( jdof ) * tdEtadu( 0, idof )    //
                                                  + tFollowerdVgp2deta2 * tdEtadu( 0, idof ) * tdEtadv( 0, jdof ) );

                    tdGap2duv( idof, jdof ) = tdSolRay2du2( 0 );
                    tdEta2duv( idof, jdof ) = tdSolRay2du2( 1 );    // FIXME: this is only valid for 2D line elements
                }
            }

            Matrix< DDRMat > tdGapvec2du2( tSpaceDim, tNumDofs * tNumDofs );
            Matrix< DDRMat > tdGapvec2duv( tSpaceDim, tNumDofs * tNumDofs );
            Matrix< DDRMat > tdGapvec2dv2 = tLeaderNormal * trans( vectorize( tdGap2dv2 ) );

            uint tCounter = 0;
            for ( uint idof = 0; idof < tNumDofs; idof++ )
            {
                for ( uint jdof = 0; jdof < tNumDofs; jdof++ )
                {
                    tdGapvec2du2.get_column( tCounter ) = tGap * tLeaderdNormal2dU2.get_column( tCounter )         //
                                                        + tLeaderdNormaldU.get_column( idof ) * tdGapdu( jdof )    //
                                                        + tLeaderdNormaldU.get_column( jdof ) * tdGapdu( idof )    //
                                                        + tLeaderNormal * tdGap2du2( idof, jdof );

                    tdGapvec2duv.get_column( tCounter ) = tLeaderNormal * tdGap2duv( idof, jdof )    //
                                                        + tLeaderdNormaldU.get_column( idof ) * tdGapdv( jdof );
                    tCounter++;
                }
            }

            aGapData->set_second_order_derivatives(
                    tSpaceDim,
                    tNumNodes,
                    tNumDofs,
                    tdGap2du2,
                    tdGap2dv2,
                    tdGap2duv,
                    tdEta2du2,
                    tdEta2dv2,
                    tdEta2duv,
                    tLeaderdNormal2dU2,
                    tdGapvec2du2,
                    tdGapvec2dv2,
                    tdGapvec2duv );
        }

        // compute derivative follower shape functions
        const Matrix< DDRMat > tFollowerShapeFunctiondu = tFollowerdNVgpdeta * tdEtadu;
        const Matrix< DDRMat > tFollowerShapeFunctiondv = tFollowerdNVgpdeta * tdEtadv;

        // compute derivatives of follower displacements
        const Matrix< DDRMat > tFollowerdDisplacementsdu = trans( tFollowerUHat ) * tFollowerShapeFunctiondu;
        Matrix< DDRMat >       tFollowerdDisplacementsdv = trans( tFollowerUHat ) * tFollowerShapeFunctiondv;

        for ( uint in = 0; in < tNumNodes; in++ )
        {
            tFollowerdDisplacementsdv( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } ) += tFollowerNVgp( in ) * tIdentity;
        }

        // compute tangential slip on leader side
        const Tangential_Slip tSlip = compute_tangential_slip(
                aDisplDofTypes,
                aLeaderPreviousFieldInterpolatorManager,
                aFollowerPreviousFieldInterpolatorManager,
                tLeaderIGGI,
                tFollowerIGGI,
                tFollowerParamPoint,
                tFollowerdNVgpdq,
                tGap,
                tLeaderNormal,
                tLeaderdNormaldU,
                tdGapdu,
                tdGapdv,
                tdEtadu,
                tdEtadv,
                tFollowerShapeFunctiondu,
                tFollowerShapeFunctiondv );

        // save results in GapData resorted such that nodes first
        aGapData->mGap                           = tGap;
        aGapData->mEta                           = tEta;
        aGapData->mLeaderNormal                  = tLeaderNormal;
        aGapData->mLeaderRefNormal               = tLeaderRefNormal;
        aGapData->mGapVec                        = tGapVector;
        aGapData->mLeaderTangentProjection       = tSlip.mProjection;
        aGapData->mLeaderTangentVelocity         = tSlip.mVelocity;
        aGapData->mFollowerDisplacements         = tFollowerVgp;
        aGapData->mFollowerPreviousDisplacements = tSlip.mFollowerPreviousDisplacements;

        aGapData->set_first_order_derivatives(
                tSpaceDim,
                tNumNodes,
                tdGapdu,
                tdGapdv,
                tdEtadu,
                tdEtadv,
                tLeaderdNormaldU,
                tdGapvecdu,
                tdGapvecdv,
                tSlip.mdVelocitydu,
                tSlip.mdVelocitydv,
                tSlip.mdVelocityduprev,
                tSlip.mdVelocitydvprev,
                tFollowerdDisplacementsdu,
                tFollowerdDisplacementsdv,
                tSlip.mFollowerPreviousdDisplacementsdu,
                tSlip.mFollowerPreviousdDisplacementsdv,
                tFollowerShapeFunctiondu,
                tFollowerShapeFunctiondv );

        // gap data evaluation flag to false, i.e. does not need to be recomputed
        aGapData->mEval = false;

        // return parametric point on follower side
        return tFollowerParamPoint;
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > Contact_Geometry::compute_eta_pair_hessian_weights(
            const Matrix< DDRMat >& aDqgByEta,
            const Matrix< DDRMat >& aCompactHessian,
            const uint              aEtaIndexI,
            const uint              aEtaIndexJ )
    {
        MORIS_ASSERT( aDqgByEta.n_rows() >= 1, "Contact_Geometry::compute_eta_pair_hessian_weights - dqg-by-eta matrix is empty." );
        MORIS_ASSERT( aCompactHessian.n_rows() >= 1, "Contact_Geometry::compute_eta_pair_hessian_weights - compact Hessian has no space-dim rows." );

        const uint tNumParamCoords  = aDqgByEta.n_cols();
        const uint tNumCompactTerms = aCompactHessian.n_cols();
        const uint tSpaceDim        = aCompactHessian.n_rows();

        MORIS_ASSERT( tNumParamCoords == 2 || tNumParamCoords == 3,
                "Contact_Geometry::compute_eta_pair_hessian_weights - only 2D and 3D parametric coordinates are supported." );
        MORIS_ASSERT( tNumCompactTerms == 3 || tNumCompactTerms == 6,
                "Contact_Geometry::compute_eta_pair_hessian_weights - unexpected compact Hessian size." );

        const Matrix< DDRMat > tDqMat = trans( aDqgByEta );    // nQ x nEta
        const Matrix< DDRMat > tDqI   = tDqMat( { 0, tNumParamCoords - 1 }, { aEtaIndexI, aEtaIndexI } );
        const Matrix< DDRMat > tDqJ   = tDqMat( { 0, tNumParamCoords - 1 }, { aEtaIndexJ, aEtaIndexJ } );

        Matrix< DDRMat > tRes( tSpaceDim, 1, 0.0 );

        for ( uint c = 0; c < tSpaceDim; ++c )
        {
            Matrix< DDRMat > tComp( tNumCompactTerms, 1, 0.0 );
            for ( uint p = 0; p < tNumCompactTerms; ++p )
            {
                tComp( p, 0 ) = aCompactHessian( c, p );
            }

            Matrix< DDRMat > tH( tNumParamCoords, tNumParamCoords, 0.0 );
            if ( tNumParamCoords == 2 )
            {
                tH( 0, 0 ) = tComp( 0, 0 );
                tH( 1, 1 ) = tComp( 1, 0 );
                tH( 0, 1 ) = tComp( 2, 0 );
                tH( 1, 0 ) = tComp( 2, 0 );
            }
            else
            {
                tH( 0, 0 ) = tComp( 0, 0 );
                tH( 1, 1 ) = tComp( 1, 0 );
                tH( 2, 2 ) = tComp( 2, 0 );
                tH( 1, 2 ) = tComp( 3, 0 );
                tH( 2, 1 ) = tComp( 3, 0 );
                tH( 0, 2 ) = tComp( 4, 0 );
                tH( 2, 0 ) = tComp( 4, 0 );
                tH( 0, 1 ) = tComp( 5, 0 );
                tH( 1, 0 ) = tComp( 5, 0 );
            }

            Matrix< DDRMat > tTmp = tH * tDqJ;
            Matrix< DDRMat > tVal = trans( tDqI ) * tTmp;
            tRes( c, 0 )          = tVal( 0, 0 );
        }

        return tRes;
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > Contact_Geometry::remap_nonconformal_rays_3d(
            const Vector< MSI::Dof_Type >& aDisplDofTypes,
            Field_Interpolator_Manager*    aLeaderFieldInterpolatorManager,
            Field_Interpolator_Manager*    aFollowerFieldInterpolatorManager,
            Field_Interpolator_Manager*    aLeaderPreviousFieldInterpolatorManager,
            Field_Interpolator_Manager*    aFollowerPreviousFieldInterpolatorManager,
            std::unique_ptr< GapData >&    aGapData,
            bool                           aEvaluateSecondDerivatives )
    {
        Field_Interpolator* tLeaderFieldInterpolator   = aLeaderFieldInterpolatorManager->get_field_interpolators_for_type( aDisplDofTypes( 0 ) );
        Field_Interpolator* tFollowerFieldInterpolator = aFollowerFieldInterpolatorManager->get_field_interpolators_for_type( aDisplDofTypes( 0 ) );

        uint const tSpaceDim     = tLeaderFieldInterpolator->get_space_dim();
        uint const tNumTimeBases = tLeaderFieldInterpolator->get_number_of_time_bases();

        // create GapData pointer
        if ( aGapData == nullptr )
        {
            aGapData = std::make_unique< GapData >();
        }

        // check if the gap data need to be evaluated
        if ( !aGapData->mEval
                && ( !aEvaluateSecondDerivatives || aGapData->mHasSecondOrderDerivatives
                        || std::abs( aGapData->mEta( 0 ) ) > 1.0 ) )
        {
            Matrix< DDRMat > tFollowerParamPoint( tSpaceDim, 1, 0.0 );
            tFollowerParamPoint( { 0, tSpaceDim - 2 }, { 0, 0 } ) = aGapData->mEta.matrix_data();
            return tFollowerParamPoint;
        }

        // Mark all orders invalid until this evaluation succeeds.
        aGapData->mEval                      = true;
        aGapData->mHasSecondOrderDerivatives = false;

        MORIS_ERROR( tSpaceDim == 2 || tSpaceDim == 3,
                "IWG::remap_nonconformal_rays - only implemented for line (2D) or surface (3D) elements." );
        MORIS_ERROR( tNumTimeBases == 1,
                "IWG::remap_nonconformal_rays - only implemented for constant time slabs." );

        // get IG geometry interpolator for leader and follower
        Geometry_Interpolator* tLeaderIGGI   = aLeaderFieldInterpolatorManager->get_IG_geometry_interpolator();
        Geometry_Interpolator* tFollowerIGGI = aFollowerFieldInterpolatorManager->get_IG_geometry_interpolator();

        const Matrix< DDRMat >& tFollowerIGNodes      = tFollowerIGGI->get_space_coeff();
        const Matrix< DDRMat >& tFollowerIGNodesParam = tFollowerIGGI->get_space_param_coeff();

        // get IP geometry interpolator for leader and follower
        Geometry_Interpolator* tLeaderIPGI   = tLeaderFieldInterpolator->get_IG_geometry_interpolator();
        Geometry_Interpolator* tFollowerIPGI = tFollowerFieldInterpolator->get_IG_geometry_interpolator();

        // get displacements for leader and follower
        const Matrix< DDRMat >& tLeaderUHat   = tLeaderFieldInterpolator->get_coeff();
        const Matrix< DDRMat >& tFollowerUHat = tFollowerFieldInterpolator->get_coeff();

        const uint tNumNodes = tLeaderUHat.n_rows();
        const uint tNumDofs  = tLeaderUHat.numel();

        MORIS_ASSERT( tNumDofs == tNumNodes * tSpaceDim,
                "IWG::remap_nonconformal_rays - Number of dofs does not match number of nodes." );

        // get geometry and displacements for leader quadrature point
        const Matrix< DDRMat >& tLeaderXgp = tLeaderIGGI->valx();

        const Matrix< DDRMat >& tLeaderUgp  = tLeaderFieldInterpolator->val();
        const Matrix< DDRMat >& tLeaderNUgp = tLeaderIPGI->NXi();

        // compute normal vector and its derivatives
        Matrix< DDRMat > tLeaderNormal;
        Matrix< DDRMat > tLeaderdNormaldU( tSpaceDim, tNumDofs );
        Matrix< DDRMat > tLeaderdNormal2dU2;
        if ( aEvaluateSecondDerivatives )
        {
            tLeaderdNormal2dU2.set_size( tSpaceDim, tNumDofs * tNumDofs );
        }
        Matrix< DDRMat > tLeaderRefNormal;

        GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry_3d(
                tLeaderFieldInterpolator,
                tLeaderIGGI,
                tLeaderNormal,
                tLeaderRefNormal,
                tLeaderdNormaldU,
                tLeaderdNormal2dU2,
                true,
                aEvaluateSecondDerivatives );

        Matrix< DDRMat > tSolRay( tSpaceDim, 1, 0.0 );
        Matrix< DDRMat > tSolRayPrev( tSpaceDim, 1, 1.0 );
        Matrix< DDRMat > tJacRayInv;
        Matrix< DDRMat > tFollowerParamPoint( tSpaceDim, 1, 0.0 );

        real       tRayResRefNorm      = 0.0;
        real       tRayResAbsNormTol   = 0.0;
        const real tRayResRefNormTol   = 1e-10;
        const real tRayResAbsTolFactor = 1e-12;
        const real tStagnationNormTol  = 1e-12;
        const real tSingularityTol     = 1e-12;
        const uint tMaxNewtonSteps     = 100;
        bool       tNewtonConverged    = false;

        // Newton loop for consistent deformed geometry
        for ( uint inew = 0; inew < tMaxNewtonSteps; inew++ )
        {
            // clip parametric coordinates to valid range
            tSolRay( 1, 0 ) = std::min( 1.0, std::max( -1.0, tSolRay( 1, 0 ) ) );
            if ( tSpaceDim == 3 )
            {
                real tEta  = std::min( 1.0, std::max( 0.0, tSolRay( 1 ) ) );
                real tZeta = std::min( 1.0, std::max( 0.0, tSolRay( 2 ) ) );
                if ( tEta + tZeta > 1.0 )
                {
                    real tInvSum = 1.0 / ( tEta + tZeta );
                    tEta *= tInvSum;
                    tZeta *= tInvSum;
                }
                tSolRay( 1 ) = tEta;
                tSolRay( 2 ) = tZeta;
            }

            // set local parameter point for follower
            tFollowerParamPoint( { 0, tSpaceDim - 2 }, { 0, 0 } ) = tSolRay( { 1, tSpaceDim - 1 }, { 0, 0 } );
            aFollowerFieldInterpolatorManager->set_space_time_from_local_IG_point( tFollowerParamPoint );

            // get geometry and displacements for follower quadrature point
            const Matrix< DDRMat >& tFollowerYgp       = tFollowerIGGI->valx();
            const Matrix< DDRMat >& tFollowerdNYgpdeta = tFollowerIGGI->dNdXi();
            const Matrix< DDRMat >& tFollowerVgp       = tFollowerFieldInterpolator->val();
            const Matrix< DDRMat >& tFollowerdNVgpdq   = tFollowerIPGI->dNdXi();

            Matrix< DDRMat > tFollowerdYgpdeta = trans( tFollowerdNYgpdeta * tFollowerIGNodes );
            Matrix< DDRMat > tFollowerdQgpdeta = tFollowerdNYgpdeta * tFollowerIGNodesParam;
            Matrix< DDRMat > tFollowerdVgpdq   = tFollowerdNVgpdq * tFollowerUHat;
            Matrix< DDRMat > tFollowerdVgpdeta = trans( tFollowerdQgpdeta * tFollowerdVgpdq );

            // residual: R = Xgp + Ugp + s*n - Ygp - Vgp
            Matrix< DDRMat > tResRay =
                    trans( tLeaderXgp - tFollowerYgp ) + tLeaderUgp - tFollowerVgp + tSolRay( 0, 0 ) * tLeaderNormal;

            // Fix the residual scales at the initial iterate. The deformed facet
            // tangents give a characteristic length, so the tolerances and the
            // singularity check below do not depend on the unit of length.
            const Matrix< DDRMat > tFollowerTangents = tFollowerdYgpdeta + tFollowerdVgpdeta;

            real tTangentLength  = 0.0;
            real tTangentProduct = 1.0;
            for ( uint iEta = 0; iEta < tSpaceDim - 1; ++iEta )
            {
                const real tLength = norm( tFollowerTangents.get_column( iEta ) );
                tTangentLength     = std::max( tTangentLength, tLength );
                tTangentProduct *= tLength;
            }

            const real tResRayNorm = norm( tResRay );
            if ( inew == 0 )
            {
                tRayResRefNorm    = tResRayNorm;
                tRayResAbsNormTol = tRayResAbsTolFactor * tTangentLength;
            }

            // Jacobian: J = [n, -(dY/deta + dV/deta)]
            Matrix< DDRMat > tJacRay( tSpaceDim, tSpaceDim );
            tJacRay( { 0, tSpaceDim - 1 }, { 0, 0 } )             = tLeaderNormal.matrix_data();
            tJacRay( { 0, tSpaceDim - 1 }, { 1, tSpaceDim - 1 } ) = -tFollowerTangents;

            // The determinant scales with the lengths of both tangents; see the 2D version
            if ( std::abs( det( tJacRay ) ) <= tSingularityTol * tTangentProduct )
            {
                break;
            }

            tJacRayInv = inv( tJacRay );

            // check for convergence
            if ( tResRayNorm <= std::max( tRayResRefNormTol * tRayResRefNorm, tRayResAbsNormTol ) )
            {
                tNewtonConverged = true;
                break;
            }

            // check for stagnation
            if ( norm( tSolRay - tSolRayPrev ) < tStagnationNormTol )
            {
                break;
            }
            tSolRayPrev = tSolRay;

            // Newton update
            tSolRay -= tJacRayInv * tResRay;
        }

        // check if Newton converged
        if ( !tNewtonConverged )
        {
            aGapData->clear_second_order_derivatives();
            aGapData->mEta.set_size( tSpaceDim - 1, 1, -2.0 );
            aGapData->mEval                                       = false;
            tFollowerParamPoint( { 0, tSpaceDim - 2 }, { 0, 0 } ) = aGapData->mEta.matrix_data();
            return tFollowerParamPoint;
        }

        MORIS_ASSERT( tNewtonConverged, "IWG::remap_nonconformal_rays - Newton did not converge." );
        MORIS_ASSERT( tSolRay( 1, 0 ) >= -1.0 && tSolRay( 1, 0 ) <= 1.0,
                "IWG::remap_nonconformal_rays - No valid intersection found (eta(0) outside bounds)." );

        // store solution
        const real             tGap       = tSolRay( 0, 0 );
        const Matrix< DDRMat > tEta       = tSolRay( { 1, tSpaceDim - 1 }, { 0, 0 } );
        const Matrix< DDRMat > tGapVector = tGap * tLeaderNormal;

        const Matrix< DDRMat >& tFollowerIPNodes     = tFollowerIPGI->get_space_coeff();
        const Matrix< DDRMat >& tFollowerdNYgpdeta   = tFollowerIGGI->dNdXi();
        const Matrix< DDRMat >& tFollowerdNYgp2deta2 = tFollowerIGGI->d2NdXi2();
        const Matrix< DDRMat >& tFollowerNVgp        = tFollowerIPGI->NXi();
        const Matrix< DDRMat >& tFollowerdNVgpdq     = tFollowerIPGI->dNdXi();
        const Matrix< DDRMat >& tFollowerdNVgp2dq2   = tFollowerIPGI->d2NdXi2();

        // IP-space geometry/displacement derivatives
        // dY/dq (IP parametric), d2Y/dq2 (compact Hessian)
        const Matrix< DDRMat > tFollowerdYgpdq   = tFollowerdNVgpdq * tFollowerIPNodes;
        const Matrix< DDRMat > tFollowerdYgp2dq2 = tFollowerdNVgp2dq2 * tFollowerIPNodes;

        // IG-to-IP chain: dq/deta, d2q/deta2
        const Matrix< DDRMat > tFollowerdQgpdeta   = tFollowerdNYgpdeta * tFollowerIGNodesParam;
        const Matrix< DDRMat > tFollowerdQgp2deta2 = tFollowerdNYgp2deta2 * tFollowerIGNodesParam;

        // displacement derivatives in IP parametric space
        const Matrix< DDRMat > tFollowerdVgpdq   = tFollowerdNVgpdq * tFollowerUHat;
        const Matrix< DDRMat > tFollowerdVgp2dq2 = tFollowerdNVgp2dq2 * tFollowerUHat;

        // IG geometry derivatives in physical space w.r.t. eta
        const Matrix< DDRMat > tFollowerdYgpdeta = trans( tFollowerdNYgpdeta * tFollowerIGNodes );

        // dNv/deta = dNv/dq * dq/deta  (shape: tNumNodes x nEta)
        // Used for dR2xi / follower second-derivative RHS assembly
        const Matrix< DDRMat > tFollowerdNVgpdeta = trans( tFollowerdQgpdeta * tFollowerdNVgpdq );
        // tFollowerdNVgpdeta: rows = tNumNodes, cols = nEta

        // Number of eta directions and compact Hessian size
        const uint nEta = tFollowerdQgpdeta.n_rows();    // 1 (2D) or 2 (3D)
        const uint nQ   = tFollowerdQgpdeta.n_cols();    // 2 (2D) or 3 (3D)

        MORIS_ERROR( nQ == 2 || nQ == 3,
                "IWG::remap_nonconformal_rays - Only implemented for q-dimension 2 or 3." );

        // Compact Hessian H(q) = d2Y/dq2 + d2V/dq2 (shape: tSpaceDim x nQSecDer), stored row-per-dim
        // The compact q-Hessian has columns [H11, H22, H12] for two and
        // [H11, H22, H33, H23, H13, H12] for three parametric coordinates,
        // matching the ordering of tFollowerdNVgp2dq2 rows.
        const Matrix< DDRMat > tHComp = trans( tFollowerdYgp2dq2 + tFollowerdVgp2dq2 );


        // d2(Y+V)/deta2 in compact form (tSpaceDim x nEtaSecDer)
        // nEtaSecDer = 1 (2D: eta,eta) or 3 (3D: eta-eta, zeta-zeta, eta-zeta)
        const uint nEtaSecDer = nEta * ( nEta + 1 ) / 2;

        // Pure second-derivative (d2q/deta2 * d(Y+V)/dq) term for all eta-pairs
        const Matrix< DDRMat > tPureSecondDerivAll = trans( tFollowerdQgp2deta2 * ( tFollowerdYgpdq + tFollowerdVgpdq ) );

        // Assemble full d2(Y+V)/deta2 including chain-rule Hessian terms
        // Compact order: (eta,eta) [, (zeta,zeta), (eta,zeta)]
        Matrix< DDRMat > tFollowerdVgp2deta2( tSpaceDim, nEtaSecDer, 0.0 );
        tFollowerdVgp2deta2.set_column( 0,
                compute_eta_pair_hessian_weights( tFollowerdQgpdeta, tHComp, 0, 0 )
                        + tPureSecondDerivAll( { 0, tSpaceDim - 1 }, { 0, 0 } ) );
        if ( nEta > 1 )
        {
            tFollowerdVgp2deta2.set_column( 1,
                    compute_eta_pair_hessian_weights( tFollowerdQgpdeta, tHComp, 1, 1 )
                            + tPureSecondDerivAll( { 0, tSpaceDim - 1 }, { 1, 1 } ) );
            tFollowerdVgp2deta2.set_column( 2,
                    compute_eta_pair_hessian_weights( tFollowerdQgpdeta, tHComp, 0, 1 )
                            + tPureSecondDerivAll( { 0, tSpaceDim - 1 }, { 2, 2 } ) );
        }

        const Matrix< DDRMat > dyv_11 = tFollowerdVgp2deta2( { 0, tSpaceDim - 1 }, { 0, 0 } );
        const Matrix< DDRMat > dyv_22 = ( nEta > 1 ) ? tFollowerdVgp2deta2( { 0, tSpaceDim - 1 }, { 1, 1 } ) : Matrix< DDRMat >( tSpaceDim, 1, 0.0 );
        const Matrix< DDRMat > dyv_12 = ( nEta > 1 ) ? tFollowerdVgp2deta2( { 0, tSpaceDim - 1 }, { 2, 2 } ) : Matrix< DDRMat >( tSpaceDim, 1, 0.0 );
        const Matrix< DDRMat > dyv_21 = dyv_12;

        const Matrix< DDRMat > tIdentity = eye( tSpaceDim, tSpaceDim );

        // --- Build dRdv and solve sv = J^{-1} * dRdv ---
        Matrix< DDRMat > t_dRdv( tSpaceDim, tNumDofs, 0.0 );
        for ( uint a = 0; a < tNumNodes; ++a )
        {
            real Nv_a = tFollowerNVgp( 0, a );
            for ( uint al = 0; al < tSpaceDim; ++al )
            {
                uint             c = a * tSpaceDim + al;
                Matrix< DDRMat > ea( tSpaceDim, 1, 0.0 );
                ea( al, 0 ) = 1.0;
                t_dRdv.set_column( c, Nv_a * ea );
            }
        }

        Matrix< DDRMat >       t_sv    = tJacRayInv * t_dRdv;    // tSpaceDim x nd2
        const Matrix< DDRMat > tdGapdv = t_sv( { 0, 0 }, { 0, tNumDofs - 1 } );
        const Matrix< DDRMat > tdEtadv = t_sv( { 1, tSpaceDim - 1 }, { 0, tNumDofs - 1 } );

        // dR2xi1dv / dR2xi2dv from dNv/deta
        Matrix< DDRMat > dR2xi1dv( tSpaceDim, tNumDofs, 0.0 );
        Matrix< DDRMat > dR2xi2dv( tSpaceDim, tNumDofs, 0.0 );
        for ( uint a = 0; a < tNumNodes; ++a )
        {
            for ( uint al = 0; al < tSpaceDim; ++al )
            {
                uint c            = a * tSpaceDim + al;
                dR2xi1dv( al, c ) = -tFollowerdNVgpdeta( a, 0 );
                if ( nEta > 1 ) dR2xi2dv( al, c ) = -tFollowerdNVgpdeta( a, 1 );
            }
        }

        // Build dRdu and solve su = J^{-1} * dRdu
        Matrix< DDRMat > t_dRdu( tSpaceDim, tNumDofs, 0.0 );
        for ( uint a = 0; a < tNumNodes; ++a )
        {
            real Nu_a = tLeaderNUgp( 0, a );
            for ( uint al = 0; al < tSpaceDim; ++al )
            {
                uint             c = a * tSpaceDim + al;
                Matrix< DDRMat > ea( tSpaceDim, 1, 0.0 );
                ea( al, 0 )                              = 1.0;
                t_dRdu( { 0, tSpaceDim - 1 }, { c, c } ) = Nu_a * ea + tGap * tLeaderdNormaldU( { 0, tSpaceDim - 1 }, { c, c } );
            }
        }

        // Residual differentiation gives J * [ds/du; deta/du] = -dR/du
        Matrix< DDRMat >       t_su    = -tJacRayInv * t_dRdu;    // tSpaceDim x nd2
        const Matrix< DDRMat > tdGapdu = t_su( { 0, 0 }, { 0, tNumDofs - 1 } );
        const Matrix< DDRMat > tdEtadu = t_su( { 1, tSpaceDim - 1 }, { 0, tNumDofs - 1 } );

        // Gap vector and its first derivatives
        const Matrix< DDRMat > tdGapvecdu = tGap * tLeaderdNormaldU + tLeaderNormal * tdGapdu;
        const Matrix< DDRMat > tdGapvecdv = tLeaderNormal * tdGapdv;

        // Derivatives of the follower shape functions through the moving contact point
        const Matrix< DDRMat > tFollowerShapeFunctiondu = tFollowerdNVgpdeta * tdEtadu;
        const Matrix< DDRMat > tFollowerShapeFunctiondv = tFollowerdNVgpdeta * tdEtadv;

        const Matrix< DDRMat > tFollowerdDisplacementsdu = trans( tFollowerUHat ) * tFollowerShapeFunctiondu;
        const Matrix< DDRMat > tFollowerdDisplacementsdv = trans( tFollowerUHat ) * tFollowerShapeFunctiondv + t_dRdv;

        const Tangential_Slip tSlip = compute_tangential_slip(
                aDisplDofTypes,
                aLeaderPreviousFieldInterpolatorManager,
                aFollowerPreviousFieldInterpolatorManager,
                tLeaderIGGI,
                tFollowerIGGI,
                tFollowerParamPoint,
                tFollowerdNVgpdq,
                tGap,
                tLeaderNormal,
                tLeaderdNormaldU,
                tdGapdu,
                tdGapdv,
                tdEtadu,
                tdEtadv,
                tFollowerShapeFunctiondu,
                tFollowerShapeFunctiondv );

        // Store the results; the setters reorder the derivatives to nodes first.
        aGapData->mGap                           = tGap;
        aGapData->mEta                           = tEta;
        aGapData->mLeaderNormal                  = tLeaderNormal;
        aGapData->mLeaderRefNormal               = tLeaderRefNormal;
        aGapData->mGapVec                        = tGapVector;
        aGapData->mLeaderTangentProjection       = tSlip.mProjection;
        aGapData->mLeaderTangentVelocity         = tSlip.mVelocity;
        aGapData->mFollowerDisplacements         = tFollowerFieldInterpolator->val();
        aGapData->mFollowerPreviousDisplacements = tSlip.mFollowerPreviousDisplacements;

        aGapData->set_matrix_sizes( tSpaceDim, tNumDofs, tNumNodes, false );

        aGapData->set_first_order_derivatives(
                tSpaceDim,
                tNumNodes,
                tdGapdu,
                tdGapdv,
                tdEtadu,
                tdEtadv,
                tLeaderdNormaldU,
                tdGapvecdu,
                tdGapvecdv,
                tSlip.mdVelocitydu,
                tSlip.mdVelocitydv,
                tSlip.mdVelocityduprev,
                tSlip.mdVelocitydvprev,
                tFollowerdDisplacementsdu,
                tFollowerdDisplacementsdv,
                tSlip.mFollowerPreviousdDisplacementsdu,
                tSlip.mFollowerPreviousdDisplacementsdv,
                tFollowerShapeFunctiondu,
                tFollowerShapeFunctiondv );

        // Seitz assembly needs first derivatives only. The DOF-pair loops below
        // are quadratic in the number of dofs, so evaluate them on request.
        if ( aEvaluateSecondDerivatives )
        {
            // Storage for second-order sensitivities
            Matrix< DDRMat > tdGap2dv2( tNumDofs, tNumDofs, 0.0 );
            Matrix< DDRMat > tdGap2du2( tNumDofs, tNumDofs, 0.0 );
            Matrix< DDRMat > tdGap2duv( tNumDofs, tNumDofs, 0.0 );
            Matrix< DDRMat > tdEta2dv2( nEta * tNumDofs, tNumDofs, 0.0 );
            Matrix< DDRMat > tdEta2du2( nEta * tNumDofs, tNumDofs, 0.0 );
            Matrix< DDRMat > tdEta2duv( nEta * tNumDofs, tNumDofs, 0.0 );

            // Extract first derivatives as vectors for faster access
            Matrix< DDRMat > detadu_vec  = tdEtadu.get_row( 0 );
            Matrix< DDRMat > detadv_vec  = tdEtadv.get_row( 0 );
            Matrix< DDRMat > dzetadu_vec = ( nEta > 1 ) ? tdEtadu.get_row( 1 ) : Matrix< DDRMat >( 1, tNumDofs, 0.0 );
            Matrix< DDRMat > dzetadv_vec = ( nEta > 1 ) ? tdEtadv.get_row( 1 ) : Matrix< DDRMat >( 1, tNumDofs, 0.0 );

            const uint       tNcols = tNumDofs * tNumDofs;
            Matrix< DDRMat > tRHS_vv( tSpaceDim, tNcols, 0.0 );
            Matrix< DDRMat > tRHS_uu( tSpaceDim, tNcols, 0.0 );
            Matrix< DDRMat > tRHS_uv( tSpaceDim, tNcols, 0.0 );

            // Vectorized RHS assembly: process all columns at once
            for ( uint tCol = 0; tCol < tNcols; ++tCol )
            {
                uint i      = tCol / tNumDofs;
                uint j      = tCol % tNumDofs;
                uint tColUU = i * tNumDofs + j;

                real detadu_i  = detadu_vec( 0, i );
                real detadu_j  = detadu_vec( 0, j );
                real detadv_i  = detadv_vec( 0, i );
                real detadv_j  = detadv_vec( 0, j );
                real dzetadu_i = ( nEta > 1 ) ? dzetadu_vec( 0, i ) : 0.0;
                real dzetadu_j = ( nEta > 1 ) ? dzetadu_vec( 0, j ) : 0.0;
                real dzetadv_i = ( nEta > 1 ) ? dzetadv_vec( 0, i ) : 0.0;
                real dzetadv_j = ( nEta > 1 ) ? dzetadv_vec( 0, j ) : 0.0;

                Matrix< DDRMat > H_uu = dyv_11 * ( detadu_i * detadu_j );
                Matrix< DDRMat > H_vv = dyv_11 * ( detadv_i * detadv_j );
                Matrix< DDRMat > H_uv = dyv_11 * ( detadu_i * detadv_j );

                if ( nEta > 1 )
                {
                    H_uu += dyv_12 * ( detadu_i * dzetadu_j );
                    H_uu += dyv_21 * ( dzetadu_i * detadu_j );
                    H_uu += dyv_22 * ( dzetadu_i * dzetadu_j );

                    H_vv += dyv_12 * ( detadv_i * dzetadv_j );
                    H_vv += dyv_21 * ( dzetadv_i * detadv_j );
                    H_vv += dyv_22 * ( dzetadv_i * dzetadv_j );

                    H_uv += dyv_12 * ( detadu_i * dzetadv_j );
                    H_uv += dyv_21 * ( dzetadu_i * detadv_j );
                    H_uv += dyv_22 * ( dzetadu_i * dzetadv_j );
                }

                // rhs matrices are tSpaceDim x 1; we will assign into tRHS_* at column tCol
                Matrix< DDRMat > rhs_uu = H_uu;
                rhs_uu( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= tGap * tLeaderdNormal2dU2( { 0, tSpaceDim - 1 }, { tColUU, tColUU } );
                rhs_uu( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= tLeaderdNormaldU( { 0, tSpaceDim - 1 }, { i, i } ) * tdGapdu( 0, j );
                rhs_uu( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= tLeaderdNormaldU( { 0, tSpaceDim - 1 }, { j, j } ) * tdGapdu( 0, i );

                Matrix< DDRMat > rhs_vv = H_vv;
                rhs_vv( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= dR2xi1dv( { 0, tSpaceDim - 1 }, { j, j } ) * detadv_i;
                if ( nEta > 1 ) rhs_vv( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= dR2xi2dv( { 0, tSpaceDim - 1 }, { j, j } ) * dzetadv_i;
                rhs_vv( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= dR2xi1dv( { 0, tSpaceDim - 1 }, { i, i } ) * detadv_j;
                if ( nEta > 1 ) rhs_vv( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= dR2xi2dv( { 0, tSpaceDim - 1 }, { i, i } ) * dzetadv_j;

                Matrix< DDRMat > rhs_uv = H_uv;
                rhs_uv( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= tLeaderdNormaldU( { 0, tSpaceDim - 1 }, { i, i } ) * tdGapdv( 0, j );
                rhs_uv( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= dR2xi1dv( { 0, tSpaceDim - 1 }, { j, j } ) * detadu_i;
                if ( nEta > 1 ) rhs_uv( { 0, tSpaceDim - 1 }, { 0, 0 } ) -= dR2xi2dv( { 0, tSpaceDim - 1 }, { j, j } ) * dzetadu_i;

                // Assign into RHS matrices using scalar writes to avoid subview/moris::Matrix mismatch
                for ( uint c = 0; c < tSpaceDim; ++c )
                {
                    tRHS_uu( c, tCol ) = rhs_uu( c, 0 );
                    tRHS_vv( c, tCol ) = rhs_vv( c, 0 );
                    tRHS_uv( c, tCol ) = rhs_uv( c, 0 );
                }
            }

            // Batched linear solves: J^{-1} * RHS
            Matrix< DDRMat > tSol_vv = tJacRayInv * tRHS_vv;    // tSpaceDim x tNcols
            Matrix< DDRMat > tSol_uu = tJacRayInv * tRHS_uu;    // tSpaceDim x tNcols
            Matrix< DDRMat > tSol_uv = tJacRayInv * tRHS_uv;    // tSpaceDim x tNcols

            // Unpack: column index = j*tNumDofs + i  => d2X(i,j) = sol(row, j*N+i)
            for ( uint idof = 0; idof < tNumDofs; ++idof )
            {
                for ( uint jdof = 0; jdof < tNumDofs; ++jdof )
                {
                    uint tCol = idof * tNumDofs + jdof;

                    tdGap2dv2( idof, jdof ) = tSol_vv( 0, tCol );
                    tdGap2du2( idof, jdof ) = tSol_uu( 0, tCol );
                    tdGap2duv( idof, jdof ) = tSol_uv( 0, tCol );

                    for ( uint iEta = 0; iEta < nEta; ++iEta )
                    {
                        tdEta2dv2( iEta * tNumDofs + idof, jdof ) = tSol_vv( 1 + iEta, tCol );
                        tdEta2du2( iEta * tNumDofs + idof, jdof ) = tSol_uu( 1 + iEta, tCol );
                        tdEta2duv( iEta * tNumDofs + idof, jdof ) = tSol_uv( 1 + iEta, tCol );
                    }
                }
            }

            // -----------------------------------------------------------------------
            // Gap vector and its derivatives
            // -----------------------------------------------------------------------


            // Assemble gap vector second derivatives directly into the destination layout.
            Matrix< DDRMat > tdGapvec2du2( tSpaceDim, tNcols, 0.0 );
            Matrix< DDRMat > tdGapvec2duv( tSpaceDim, tNcols, 0.0 );
            Matrix< DDRMat > tdGapvec2dv2( tSpaceDim, tNcols, 0.0 );

            for ( uint idof = 0; idof < tNumDofs; ++idof )
            {
                for ( uint jdof = 0; jdof < tNumDofs; ++jdof )
                {
                    const uint tCol = idof * tNumDofs + jdof;

                    for ( uint c = 0; c < tSpaceDim; ++c )
                    {
                        tdGapvec2du2( c, tCol ) = tGap * tLeaderdNormal2dU2( c, tCol )
                                                + tLeaderdNormaldU( c, idof ) * tdGapdu( 0, jdof )
                                                + tLeaderdNormaldU( c, jdof ) * tdGapdu( 0, idof )
                                                + tLeaderNormal( c, 0 ) * tdGap2du2( idof, jdof );

                        tdGapvec2duv( c, tCol ) = tLeaderdNormaldU( c, idof ) * tdGapdv( 0, jdof )
                                                + tLeaderNormal( c, 0 ) * tdGap2duv( idof, jdof );
                        tdGapvec2dv2( c, tCol ) = tLeaderNormal( c, 0 ) * tdGap2dv2( idof, jdof );
                    }
                }
            }


            aGapData->set_second_order_matrix_sizes_3d( tSpaceDim, tNumDofs, tNumDofs );

            aGapData->set_second_order_derivatives_3d(
                    tSpaceDim,
                    tNumNodes,
                    tNumDofs,
                    tdGap2du2,
                    tdGap2dv2,
                    tdGap2duv,
                    tdEta2du2,
                    tdEta2dv2,
                    tdEta2duv,
                    tLeaderdNormal2dU2,
                    tdGapvec2du2,
                    tdGapvec2dv2,
                    tdGapvec2duv );
        }

        aGapData->mEval = false;

        return tFollowerParamPoint;
    }
}    // namespace moris::fem
