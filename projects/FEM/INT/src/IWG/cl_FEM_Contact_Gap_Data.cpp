/* Copyright (c) 2026 University of Colorado. Licensed under the MIT license. */
#include "cl_FEM_Contact_Gap_Data.hpp"
#include "fn_cross.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "fn_dot.hpp"
#include "fn_eye.hpp"
#include "fn_norm.hpp"
#include "fn_trans.hpp"
#include <cmath>

namespace moris::fem
{
    void GapData::compute_outward_normal_at_gp_for_linear_deformed_geometry(
            Field_Interpolator*    aLeaderFieldInterpolator,
            Geometry_Interpolator* aLeaderIGGI,
            Matrix< DDRMat >&      aLeaderNormal,
            Matrix< DDRMat >&      aLeaderRefNormal,
            Matrix< DDRMat >&      aLeaderdNormaldU,
            Matrix< DDRMat >&      aLeaderdNormal2dU2,
            const bool             aEvaluateLinearization )
    {
        // get the space dimension
        const uint tSpaceDim = aLeaderFieldInterpolator->get_space_dim();

        // get coordinates (global and parametric) of IG nodes
        const Matrix< DDRMat >& tLeaderIGNodes      = aLeaderIGGI->get_space_coeff();
        const Matrix< DDRMat >& tLeaderIGNodesParam = aLeaderIGGI->get_space_param_coeff();

        // get displacements for leader
        const Matrix< DDRMat >& tLeaderUHat = aLeaderFieldInterpolator->get_coeff();

        // determine number of IP nodes and dofs (assume same for leader and follower)
        const uint tNumNodes = tLeaderUHat.n_rows();
        const uint tNumDofs  = tLeaderUHat.numel();

        const uint tNumIGNodes = tLeaderIGNodes.n_rows();

        MORIS_ASSERT( tNumDofs == tNumNodes * tSpaceDim,
                "IWG::remap_nonconformal_rays - Number of dofs does not match number of nodes." );

        // get displacements at IG Nodes of leader
        Matrix< DDRMat > tLeaderUIGNodes( tSpaceDim, tNumIGNodes );
        Matrix< DDRMat > tLeaderNUIGNodes( tSpaceDim, tNumDofs );

        const Matrix< DDRMat > tLeaderParamSpaceTime        = aLeaderFieldInterpolator->get_space_time();
        Matrix< DDRMat >       tLeaderIGNodesParamSpaceTime = tLeaderParamSpaceTime;

        for ( uint in = 0; in < tNumIGNodes; in++ )
        {
            tLeaderIGNodesParamSpaceTime( { 0, tSpaceDim - 1 }, { 0, 0 } ) =
                    trans( tLeaderIGNodesParam( { in, in }, { 0, tSpaceDim - 1 } ) );
            aLeaderFieldInterpolator->set_space_time( tLeaderIGNodesParamSpaceTime );

            tLeaderUIGNodes.get_column( in ) = aLeaderFieldInterpolator->val().matrix_data();

            const Matrix< DDRMat > tLeaderNUIGNodesTilde = aLeaderFieldInterpolator->N().matrix_data();

            tLeaderNUIGNodes( { in, in }, { 0, tNumDofs - 1 } ) = tLeaderNUIGNodesTilde( { 0, 0 }, { 0, tNumDofs - 1 } );
        }
        aLeaderFieldInterpolator->set_space_time( tLeaderParamSpaceTime );

        // compute difference of shape functions at IG nodes
        const Matrix< DDRMat > tLeaderDifNUIGNodes =
                tLeaderNUIGNodes( { 1, 1 }, { 0, tNumDofs - 1 } )    //
                - tLeaderNUIGNodes( { 0, 0 }, { 0, tNumDofs - 1 } );

        // compute position of IG nodes in the deformed configuration
        const Matrix< DDRMat > tLeaderDefIGNodes = trans( tLeaderIGNodes ) + tLeaderUIGNodes;

        //        const Matrix< DDRMat >& tLeaderUgp     = aLeaderFieldInterpolator->val();
        //        const Matrix< DDRMat >& tLeaderNUgp    = tLeaderIPGI->NXi();
        //        const Matrix< DDRMat >& tLeaderdNUgpdr = tLeaderIPGI->dNdXi();
        //
        //        // compute derivatives along IG element side
        //        const Matrix< DDRMat > tLeaderdXgpdxi = trans( tLeaderdNXgpdxi * tLeaderIGNodes );
        //        const Matrix< DDRMat > tLeaderRgp     = tLeaderNXgp * tLeaderIGNodesParam;
        //        const Matrix< DDRMat > tLeaderdRgpdxi = tLeaderdNXgpdxi * tLeaderIGNodesParam;
        //        const Matrix< DDRMat > tLeaderdUgpdr  = tLeaderdNUgpdr * tLeaderUHat;
        //
        //        const Matrix< DDRMat > tLeaderdUgpdxi  = trans( tLeaderdRgpdxi * tLeaderdUgpdr );
        //        const Matrix< DDRMat > tLeaderdNUgpdxi = trans( tLeaderdRgpdxi * tLeaderdNUgpdr );


        // compute outwards pointing normal vector at the leader quadrature point
        const Matrix< DDRMat > RotMat             = { { 0, 1 }, { -1, 0 } };    // FIXME: this is only valid for 2D line elements
        const Matrix< DDRMat > tLeaderNormalTilde = RotMat * ( tLeaderDefIGNodes.get_column( 1 ) - tLeaderDefIGNodes.get_column( 0 ) );

        aLeaderRefNormal = RotMat * trans( tLeaderIGNodes.get_row( 1 ) - tLeaderIGNodes.get_row( 0 ) );
        aLeaderRefNormal = 1.0 / norm( aLeaderRefNormal ) * aLeaderRefNormal;

        const real tNtildeSquared = dot( tLeaderNormalTilde, tLeaderNormalTilde );
        const real tNtildeOm12    = 1.0 / std::sqrt( tNtildeSquared );
        const real tNtildeOm32    = std::pow( tNtildeSquared, -1.5 );
        const real tNtilde3Om52   = 3.0 * std::pow( tNtildeSquared, -2.5 );

        aLeaderNormal = tNtildeOm12 * tLeaderNormalTilde;

        if ( aEvaluateLinearization )
        {
            // compute first derivative of the normal vector with respect to the leader dofs
            const Matrix< DDRMat > tIdentity = eye( tSpaceDim, tSpaceDim );

            const Matrix< DDRMat > tPreMultiply =
                    ( tNtildeOm12 * tIdentity - tNtildeOm32 * tLeaderNormalTilde * trans( tLeaderNormalTilde ) ) * RotMat;

            //        aLeaderdNormaldU =                                                           //
            //                tPreMultiply * ( tLeaderNUIGNodes( { tSpaceDim, tSpaceDim + 1 }, { 0, tNumDofs - 1 } ) -    //
            //                                 tLeaderNUIGNodes( { 0, tSpaceDim - 1 }, { 0, tNumDofs - 1 } ) );

            // Fixme: see for better solution above but requires reordering of the dof indices
            for ( uint in = 0; in < tNumNodes; in++ )
            {
                aLeaderdNormaldU( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } ) =
                        tLeaderDifNUIGNodes( in ) * tPreMultiply * tIdentity;
            }

            // compute second derivative of the normal vector with respect to the leader dofs
            const Matrix< DDRMat > tLeaderNormalAux = trans( RotMat ) * tLeaderNormalTilde;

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
                                                - tNtildeOm32 * ( RotMat( idim, id ) * tLeaderNormalAux( jd )                            //
                                                                  + RotMat( idim, jd ) * tLeaderNormalAux( id )                          //
                                                                  + tLeaderNormalTilde( idim ) * tIdentity( id, jd ) ) )                 //
                                        * tLeaderDifNUIGNodes( in ) * tLeaderDifNUIGNodes( jn );
                                tCounter++;
                            }
                        }
                    }
                }
                tCounter = 0;
            }
        }
    }

    //------------------------------------------------------------------------------

    void GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry(
            Field_Interpolator*    aLeaderFieldInterpolator,
            Geometry_Interpolator* aLeaderIGGI,
            Matrix< DDRMat >&      aLeaderNormal,
            Matrix< DDRMat >&      aLeaderRefNormal,
            Matrix< DDRMat >&      aLeaderdNormaldU,
            Matrix< DDRMat >&      aLeaderdNormal2dU2,
            const bool             aEvaluateLinearization,
            const bool             aEvaluateSecondDerivatives )
    {
        // get geometry and displacements for leader quadrature point
        // const Matrix< DDRMat >& tLeaderXgp      = tLeaderIGGI->valx(); // global coordinates at quadrature points
        const Matrix< DDRMat >& tLeaderNXgp     = aLeaderIGGI->NXi();    // shape functions at quadrature points
        const Matrix< DDRMat >& tLeaderdNXgpdxi = aLeaderIGGI->dNdXi();

        // get IP geometry interpolator for leader
        Geometry_Interpolator* tLeaderIPGI = aLeaderFieldInterpolator->get_IG_geometry_interpolator();
        // const Matrix< DDRMat >& tLeaderUgp     = tLeaderFieldInterpolator->val();
        // const Matrix< DDRMat >& tLeaderNUgp    = tLeaderIPGI->NXi();
        const Matrix< DDRMat >& tLeaderdNUgpdr = tLeaderIPGI->dNdXi();

        // get coordinates (global and parametric) of IG nodes
        const Matrix< DDRMat >& tLeaderIGNodes      = aLeaderIGGI->get_space_coeff();
        const Matrix< DDRMat >& tLeaderIGNodesParam = aLeaderIGGI->get_space_param_coeff();

        // get displacements for leader
        const Matrix< DDRMat >& tLeaderUHat = aLeaderFieldInterpolator->get_coeff();

        // compute derivatives along IG element side
        const Matrix< DDRMat > tLeaderdXgpdxi = trans( tLeaderdNXgpdxi * tLeaderIGNodes );
        const Matrix< DDRMat > tLeaderRgp     = tLeaderNXgp * tLeaderIGNodesParam;
        const Matrix< DDRMat > tLeaderdRgpdxi = tLeaderdNXgpdxi * tLeaderIGNodesParam;
        const Matrix< DDRMat > tLeaderdUgpdr  = tLeaderdNUgpdr * tLeaderUHat;

        const Matrix< DDRMat > tLeaderdUgpdxi  = trans( tLeaderdRgpdxi * tLeaderdUgpdr );
        const Matrix< DDRMat > tLeaderdNUgpdxi = trans( tLeaderdRgpdxi * tLeaderdNUgpdr );

        // compute outwards pointing normal vector at the leader quadrature point
        const Matrix< DDRMat > RotMat             = { { 0, 1 }, { -1, 0 } };    // FIXME: this is only valid for 2D line elements
        const Matrix< DDRMat > tLeaderNormalTilde = RotMat * ( tLeaderdXgpdxi + tLeaderdUgpdxi );

        aLeaderRefNormal = RotMat * ( tLeaderdXgpdxi );
        aLeaderRefNormal = 1.0 / norm( aLeaderRefNormal ) * aLeaderRefNormal;

        const real tNtildeSquared = dot( tLeaderNormalTilde, tLeaderNormalTilde );
        const real tNtildeOm12    = 1.0 / std::sqrt( tNtildeSquared );
        const real tNtildeOm32    = std::pow( tNtildeSquared, -1.5 );

        aLeaderNormal = tNtildeOm12 * tLeaderNormalTilde;

        if ( aEvaluateLinearization )
        {
            // get the space dimension
            const uint tSpaceDim = aLeaderFieldInterpolator->get_space_dim();

            // determine number of IP nodes
            const uint tNumNodes = tLeaderUHat.n_rows();

            // compute first derivative of the normal vector with respect to the leader dofs
            const Matrix< DDRMat > tIdentity = eye( tSpaceDim, tSpaceDim );

            const Matrix< DDRMat > tPreMultiply =
                    ( tNtildeOm12 * tIdentity - tNtildeOm32 * tLeaderNormalTilde * trans( tLeaderNormalTilde ) ) * RotMat;

            for ( uint in = 0; in < tNumNodes; in++ )
            {
                aLeaderdNormaldU( { 0, tSpaceDim - 1 }, { in * tSpaceDim, in * tSpaceDim + 1 } ) =
                        tLeaderdNUgpdxi( in ) * tPreMultiply * tIdentity;
            }

            if ( aEvaluateSecondDerivatives )
            {
                const real tNtilde3Om52 = 3.0 * std::pow( tNtildeSquared, -2.5 );
                // compute second derivative of the normal vector with respect to the leader dofs
                const Matrix< DDRMat > tLeaderNormalAux = trans( RotMat ) * tLeaderNormalTilde;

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
                                                    - tNtildeOm32 * ( RotMat( idim, id ) * tLeaderNormalAux( jd )                            //
                                                                      + RotMat( idim, jd ) * tLeaderNormalAux( id )                          //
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

    //------------------------------------------------------------------------------

    Matrix< DDRMat > GapData::compute_tangential_plane_projector( const Matrix< DDRMat >& aNormal )
    {
        // compute tangential plane projector
        const uint tSpaceDim = aNormal.numel();

        // check if space dimension is two or three
        MORIS_ERROR( tSpaceDim == 2 || tSpaceDim == 3,
                "IWG_Isotropic_Struc_Nonlinear_Contact_Mlika::compute_tangential_plane_projector - Only two and three dimensional cases are implemented." );

        // initialize tangential plane projector with identity matrix
        Matrix< DDRMat > tTangentialPlane = eye( tSpaceDim, tSpaceDim );

        for ( uint i = 0; i < tSpaceDim; i++ )
        {
            for ( uint j = 0; j < tSpaceDim; j++ )
            {
                tTangentialPlane( i, j ) = -aNormal( i ) * aNormal( j );
            }
        }

        return tTangentialPlane;
    }

    //------------------------------------------------------------------------------

    void GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry_3d(
            Field_Interpolator*    aLeaderFieldInterpolator,
            Geometry_Interpolator* aLeaderIGGI,
            Matrix< DDRMat >&      aLeaderNormal,
            Matrix< DDRMat >&      aLeaderRefNormal,
            Matrix< DDRMat >&      aLeaderdNormaldU,
            Matrix< DDRMat >&      aLeaderdNormal2dU2,
            const bool             aEvaluateLinearization )
    {
        aLeaderdNormaldU.fill( 0.0 );
        aLeaderdNormal2dU2.fill( 0.0 );

        // sint tNiter = (sint)gLogger.get_iteration( "NonLinearAlgorithm", "Newton", "Solve", true );

        // get geometry and displacements for leader quadrature point
        // const Matrix< DDRMat >& tLeaderXgp      = tLeaderIGGI->valx(); // global coordinates at quadrature points
        const Matrix< DDRMat >& tLeaderNXgp     = aLeaderIGGI->NXi();    // shape functions at quadrature points
        const Matrix< DDRMat >& tLeaderdNXgpdxi = aLeaderIGGI->dNdXi();

        // get IP geometry interpolator for leader

        // const Matrix< DDRMat >& tLeaderUgp     = tLeaderFieldInterpolator->val();
        // const Matrix< DDRMat >& tLeaderNUgp    = tLeaderIPGI->NXi();

        // get coordinates (global and parametric) of IG nodes
        const Matrix< DDRMat >& tLeaderIGNodes      = aLeaderIGGI->get_space_coeff();
        const Matrix< DDRMat >& tLeaderIGNodesParam = aLeaderIGGI->get_space_param_coeff();

        Geometry_Interpolator* tLeaderIPGI = aLeaderFieldInterpolator->get_IG_geometry_interpolator();

        const Matrix< DDRMat >& tLeaderdNUgpdr = tLeaderIPGI->dNdXi();

        // get displacements for leader
        const Matrix< DDRMat >& tLeaderUHat = aLeaderFieldInterpolator->get_coeff();

        // compute derivatives along IG element side
        const Matrix< DDRMat > tLeaderdXgpdxi = trans( tLeaderdNXgpdxi * tLeaderIGNodes );
        const Matrix< DDRMat > tLeaderRgp     = tLeaderNXgp * tLeaderIGNodesParam;
        const Matrix< DDRMat > tLeaderdRgpdxi = tLeaderdNXgpdxi * tLeaderIGNodesParam;
        const Matrix< DDRMat > tLeaderdUgpdr  = tLeaderdNUgpdr * tLeaderUHat;

        const Matrix< DDRMat > tLeaderdUgpdxi  = trans( tLeaderdRgpdxi * tLeaderdUgpdr );
        const Matrix< DDRMat > tLeaderdNUgpdxi = trans( tLeaderdRgpdxi * tLeaderdNUgpdr );

        // compute outwards pointing normal vector at the leader quadrature point
        const uint       tSpaceDim = aLeaderFieldInterpolator->get_space_dim();
        Matrix< DDRMat > tLeaderNormalTilde;
        Matrix< DDRMat > RotMat;
        real             tNtildeSquared = 0.0;
        real             tNtildeOm12    = 0.0;
        const uint       tNumNodes      = tLeaderUHat.n_rows();
        Matrix< DDRMat > t1;
        Matrix< DDRMat > t2;
        if ( tSpaceDim == 2 )
        {
            RotMat             = { { 0, 1 }, { -1, 0 } };
            tLeaderNormalTilde = RotMat * ( tLeaderdXgpdxi + tLeaderdUgpdxi );

            aLeaderRefNormal    = RotMat * ( tLeaderdXgpdxi );
            const real tRefNorm = norm( aLeaderRefNormal );
            MORIS_ERROR( tRefNorm > MORIS_REAL_EPS,
                    "GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry - reference normal has zero magnitude." );
            aLeaderRefNormal = 1.0 / tRefNorm * aLeaderRefNormal;

            tNtildeSquared = dot( tLeaderNormalTilde, tLeaderNormalTilde );
            MORIS_ERROR( tNtildeSquared > MORIS_REAL_EPS,
                    "GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry - deformed normal has zero magnitude." );
            tNtildeOm12 = 1.0 / std::sqrt( tNtildeSquared );


            aLeaderNormal = tNtildeOm12 * tLeaderNormalTilde;
        }
        else
        {
            // ============================================================
            // 3D SURFACE ELEMENT: n = (x_u + u_u) x (x_v + u_v)
            // ============================================================

            // --- Tangents in parametric directions ---
            const Matrix< DDRMat > tmp     = trans( tLeaderdNXgpdxi * tLeaderIGNodes );
            const Matrix< DDRMat > tDxDxi  = tmp.get_column( 0 );
            const Matrix< DDRMat > tDxDeta = tmp.get_column( 1 );

            const Matrix< DDRMat > tmp_2   = trans( tLeaderdRgpdxi * tLeaderdUgpdr );
            const Matrix< DDRMat > tDuDxi  = tmp_2.get_column( 0 );
            const Matrix< DDRMat > tDuDeta = tmp_2.get_column( 1 );

            t1 = tDxDxi + tDuDxi;
            t2 = tDxDeta + tDuDeta;

            Matrix< DDRMat > t1_ref = tDxDxi;
            Matrix< DDRMat > t2_ref = tDxDeta;

            // --- Reference normal ---
            aLeaderRefNormal    = moris::cross( t1_ref, t2_ref );
            const real tRefNorm = norm( aLeaderRefNormal );
            MORIS_ERROR( tRefNorm > MORIS_REAL_EPS,
                    "GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry - reference normal has zero magnitude." );
            aLeaderRefNormal = ( 1.0 / tRefNorm ) * aLeaderRefNormal;

            // --- Deformed normal ---
            tLeaderNormalTilde = moris::cross( t1, t2 );

            const real tNorm = norm( tLeaderNormalTilde );
            MORIS_ERROR( tNorm > MORIS_REAL_EPS,
                    "GapData::compute_outward_normal_at_gp_for_consistent_deformed_geometry - deformed normal has zero magnitude." );
            aLeaderNormal = ( 1.0 / tNorm ) * tLeaderNormalTilde;
        }
        // ============================================================
        // LINEARIZATION
        // ============================================================
        const uint       tNumDofs = tNumNodes * tSpaceDim;
        Matrix< DDRMat > dngpt( tSpaceDim, tNumDofs, 0.0 );
        const real       tGamma = dot( tLeaderNormalTilde, tLeaderNormalTilde );
        const real       tNormN = std::sqrt( tGamma );
        Matrix< DDRMat > Pn;
        if ( aEvaluateLinearization )
        {
            if ( tSpaceDim == 2 )
            {
                // Assemble dngpt for 2D: derivative of n_tilde = RotMat * derivative of tangent
                // Build as 2x2 blocks per node, then concatenate horizontally
                for ( uint a = 0; a < tNumNodes; ++a )
                {
                    const real             c     = tLeaderdNUgpdxi( a, 0 );
                    const Matrix< DDRMat > block = c * RotMat;    // 2x2 block

                    // Assign the two columns of this block to dngpt
                    for ( uint dir = 0; dir < 2; ++dir )
                    {
                        const uint col = a * 2 + dir;
                        dngpt.set_column( col, block.get_column( dir ) );
                    }
                }

                Pn = ( eye( 2, 2 ) / tNormN
                        - ( tLeaderNormalTilde * trans( tLeaderNormalTilde ) ) / std::pow( tGamma, 1.5 ) );
            }
            else
            {
                // --- Assemble dngpt: first derivatives of n_tilde for all DOFs (columns)
                for ( uint a = 0; a < tNumNodes; ++a )
                {
                    for ( uint dir = 0; dir < tSpaceDim; ++dir )
                    {
                        const uint col = a * tSpaceDim + dir;

                        Matrix< DDRMat > ea( tSpaceDim, 1, 0.0 );
                        ea( dir ) = 1.0;

                        const real c1 = tLeaderdNUgpdxi( a, 0 );
                        const real c2 = tLeaderdNUgpdxi( a, 1 );

                        const Matrix< DDRMat > dt1_du = c1 * ea;
                        const Matrix< DDRMat > dt2_du = c2 * ea;

                        // --- d(n_tilde) ---
                        Matrix< DDRMat > dNtilde_du = moris::cross( dt1_du, t2 ) + moris::cross( t1, dt2_du );
                        dngpt.set_column( col, dNtilde_du );
                    }
                }
                Pn = eye( tSpaceDim, tSpaceDim ) / tNormN
                   - ( tLeaderNormalTilde * trans( tLeaderNormalTilde ) ) / std::pow( tNormN, 3 );
            }
        }

        // --- First derivative: dNormal/dU with projector based on n_tilde (MATLAB-consistent) ---
        aLeaderdNormaldU = Pn * dngpt;

        // --- Second derivative:
        const real tGammaMin = 1.0e-6;

        if ( tGamma > tGammaMin )
        {
            const uint tSD = tSpaceDim;
            if ( tSD == 2 )
            {
                // 2D-specific second derivative following MATLAB snippet
                // mtilde = P' * ngptilde
                Matrix< DDRMat > mtilde = trans( RotMat ) * tLeaderNormalTilde;
                const real       g3o52  = 3.0 * std::pow( tGamma, -2.5 );
                const real       g1o32  = std::pow( tGamma, -1.5 );
                Matrix< DDRMat > drs    = eye( 2, 2 );

                for ( uint a = 0; a < tNumNodes; ++a )
                {
                    for ( uint dir_a = 0; dir_a < 2; ++dir_a )
                    {
                        const uint col_a = a * 2 + dir_a;
                        for ( uint b = 0; b < tNumNodes; ++b )
                        {
                            for ( uint dir_b = 0; dir_b < 2; ++dir_b )
                            {
                                const uint col_b = b * 2 + dir_b;

                                // use derivative of shape functions along IG direction (first column)
                                const real dN_a = tLeaderdNUgpdxi( a, 0 );
                                const real dN_b = tLeaderdNUgpdxi( b, 0 );

                                for ( uint i = 0; i < 2; ++i )
                                {
                                    real term = ( g3o52 * tLeaderNormalTilde( i, 0 ) * mtilde( dir_b, 0 ) * mtilde( dir_a, 0 )
                                                  - g1o32 * ( RotMat( i, dir_a ) * mtilde( dir_b, 0 ) + RotMat( i, dir_b ) * mtilde( dir_a, 0 ) + tLeaderNormalTilde( i, 0 ) * drs( dir_a, dir_b ) ) );

                                    aLeaderdNormal2dU2( i, col_a * tNumDofs + col_b ) = term * dN_a * dN_b;
                                }
                            }
                        }
                    }
                }
            }
            else
            {
                // generalized branch (3D or higher) -- existing implementation
                for ( uint a = 0; a < tNumNodes; ++a )
                {
                    for ( uint dir_a = 0; dir_a < tSD; ++dir_a )
                    {
                        const uint col_a = a * tSD + dir_a;
                        for ( uint b = 0; b < tNumNodes; ++b )
                        {
                            for ( uint dir_b = 0; dir_b < tSD; ++dir_b )
                            {
                                const uint       col_b = b * tSD + dir_b;
                                Matrix< DDRMat > ea( tSD, 1, 0.0 );
                                Matrix< DDRMat > eb( tSD, 1, 0.0 );
                                ea( dir_a ) = 1.0;
                                eb( dir_b ) = 1.0;

                                const real c1a = tLeaderdNUgpdxi( a, 0 );
                                const real c2a = tLeaderdNUgpdxi( a, 1 );
                                const real c1b = tLeaderdNUgpdxi( b, 0 );
                                const real c2b = tLeaderdNUgpdxi( b, 1 );

                                const Matrix< DDRMat > dt1_a = c1a * ea;
                                const Matrix< DDRMat > dt2_a = c2a * ea;
                                const Matrix< DDRMat > dt1_b = c1b * eb;
                                const Matrix< DDRMat > dt2_b = c2b * eb;

                                Matrix< DDRMat > d2Ntilde( tSD, 1, 0.0 );
                                if ( tSD == 3 )
                                {
                                    d2Ntilde = moris::cross( dt1_a, dt2_b ) + moris::cross( dt1_b, dt2_a );
                                }
                                const Matrix< DDRMat > termPn = Pn * d2Ntilde;

                                Matrix< DDRMat > Qvec( tSD, 1, 0.0 );
                                for ( uint c = 0; c < tSD; ++c )
                                {
                                    for ( uint aa = 0; aa < tSD; ++aa )
                                    {
                                        for ( uint bb = 0; bb < tSD; ++bb )
                                        {
                                            real kronDelta_c_aa  = ( c == aa ) ? 1.0 : 0.0;
                                            real kronDelta_c_bb  = ( c == bb ) ? 1.0 : 0.0;
                                            real kronDelta_aa_bb = ( aa == bb ) ? 1.0 : 0.0;

                                            real term1 = -( kronDelta_c_aa * tLeaderNormalTilde( bb, 0 )
                                                                 + kronDelta_c_bb * tLeaderNormalTilde( aa, 0 )
                                                                 + tLeaderNormalTilde( c, 0 ) * kronDelta_aa_bb )
                                                       / std::pow( tGamma, 1.5 );

                                            real term2 = 3.0 * tLeaderNormalTilde( c, 0 )
                                                       * tLeaderNormalTilde( aa, 0 )
                                                       * tLeaderNormalTilde( bb, 0 )
                                                       / std::pow( tGamma, 2.5 );

                                            real vv = term1 + term2;
                                            Qvec( c, 0 ) += vv * dngpt( aa, col_a ) * dngpt( bb, col_b );
                                        }
                                    }
                                }

                                for ( uint k = 0; k < tSD; ++k )
                                {
                                    aLeaderdNormal2dU2( k, col_a * tNumDofs + col_b ) = termPn( k ) + Qvec( k, 0 );
                                }
                            }
                        }
                    }
                }
            }
        }
        return;
    }
}    // namespace moris::fem
