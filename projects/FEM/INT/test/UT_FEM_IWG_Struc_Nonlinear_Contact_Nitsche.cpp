/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_FEM_IWG_Struc_Linear_Contact_Nitsche.cpp
 *
 */

#include "cl_FEM_Contact_Gap_Data.hpp"
#include <cmath>
#include <limits>
#include <string>
#include <catch.hpp>
#include "assert.hpp"

#define protected public
#define private public
// FEM//INT//src
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_IWG.hpp"
#include "cl_FEM_Set.hpp"
#include "cl_FEM_Cluster.hpp"
#include "cl_FEM_IWG_Isotropic_Struc_Nonlinear_Contact_Seitz.hpp"
#include "cl_FEM_IWG_Isotropic_Struc_Nonlinear_Contact_Mlika.hpp"
#undef protected
#undef private

// MTK/src
#include "cl_MTK_Enums.hpp"

// FEM//INT/src
#include "cl_FEM_Enums.hpp"
#include "cl_FEM_IWG_Factory.hpp"
#include "cl_FEM_CM_Factory.hpp"
#include "cl_FEM_SP_Factory.hpp"

#include "FEM_Test_Proxy/cl_FEM_Inputs_for_Elasticity_UT.cpp"

// LINALG/src
#include "op_equal_equal.hpp"
#include "fn_norm.hpp"

using namespace moris;
using namespace fem;

void Test_IWG_Struc_Nonlinear_Contact_Nitsche(
        const IWG_Type               aIWGType,
        const fem::Constitutive_Type aConstitutiveModel,
        const real&                  aNitscheParameter,
        bool                         aUseDeformedGeometryForGap,
        bool                         aPurePenaltyFormulation,
        real                         aFrictionCoefficient = -1.0,
        Vector< real >*              aPatchForces         = nullptr,
        real                         aCurrentShear        = 0.01,
        real                         aPreviousShear       = 0.004,
        real                         aPatchCompression    = 0.02,
        uint                         aSpaceDim            = 2 )
{
    // define an epsilon environment
    real tEpsilon = 1E-6;

    // define a perturbation relative size
    real tPerturbation = 1E-6;

    // init geometry inputs
    //------------------------------------------------------------------------------
    // create geometry type
    mtk::Geometry_Type tGeometryType     = mtk::Geometry_Type::UNDEFINED;
    mtk::Geometry_Type tSideGeometryType = mtk::Geometry_Type::UNDEFINED;

    // create list of interpolation orders
    Vector< mtk::Interpolation_Order > tInterpolationOrders = {
        mtk::Interpolation_Order::LINEAR,
        mtk::Interpolation_Order::QUADRATIC,
        mtk::Interpolation_Order::CUBIC
    };

    // create list of integration orders
    Vector< mtk::Integration_Order > tIntegrationOrders = {
        mtk::Integration_Order::QUAD_2x2,
        mtk::Integration_Order::HEX_2x2x2
    };

    // create list with number of coeffs
    Matrix< DDRMat > tNumCoeffs = { { 4, 9, 16 }, { 8, 27, 64 } };

    // dof type list
    Vector< Vector< MSI::Dof_Type > > tDispDofTypes = { { MSI::Dof_Type::UX } };

    // Nitsche parameters: used to trigger in and out of contact condition
    Vector< real > tNitscheParameter = { 1.0, 100 };

    // init IWG
    //------------------------------------------------------------------------------
    // create the properties
    std::shared_ptr< fem::Property > tPropLeaderEMod = std::make_shared< fem::Property >();
    tPropLeaderEMod->set_parameters( { { { 10.0 } } } );
    tPropLeaderEMod->set_val_function( tConstValFunc_Elast );

    std::shared_ptr< fem::Property > tPropLeaderNu = std::make_shared< fem::Property >();
    tPropLeaderNu->set_parameters( { { { 0.3 } } } );
    tPropLeaderNu->set_val_function( tConstValFunc_Elast );

    std::shared_ptr< fem::Property > tPropFollowerEMod = std::make_shared< fem::Property >();
    tPropFollowerEMod->set_parameters( { { { 20.0 } } } );
    tPropFollowerEMod->set_val_function( tConstValFunc_Elast );

    std::shared_ptr< fem::Property > tPropFollowerNu = std::make_shared< fem::Property >();
    tPropFollowerNu->set_parameters( { { { 0.3 } } } );
    tPropFollowerNu->set_val_function( tConstValFunc_Elast );

    // define constitutive models
    fem::CM_Factory tCMFactory;

    std::shared_ptr< fem::Constitutive_Model > tCMLeaderStruct =
            tCMFactory.create_CM( aConstitutiveModel );
    tCMLeaderStruct->set_dof_type_list( tDispDofTypes );
    tCMLeaderStruct->set_property( tPropLeaderEMod, "YoungsModulus" );
    tCMLeaderStruct->set_property( tPropLeaderNu, "PoissonRatio" );
    tCMLeaderStruct->set_local_properties();

    std::shared_ptr< fem::Constitutive_Model > tCMFollowerStruct =
            tCMFactory.create_CM( aConstitutiveModel );
    tCMFollowerStruct->set_dof_type_list( tDispDofTypes );
    tCMFollowerStruct->set_property( tPropFollowerEMod, "YoungsModulus" );
    tCMFollowerStruct->set_property( tPropFollowerNu, "PoissonRatio" );
    tCMFollowerStruct->set_local_properties();

    // define stabilization parameters
    fem::SP_Factory tSPFactory;

    std::shared_ptr< fem::Stabilization_Parameter > tSPNitscheInterface =
            tSPFactory.create_SP( fem::Stabilization_Type::NITSCHE_INTERFACE );
    tSPNitscheInterface->set_parameters( { { { aNitscheParameter } } } );
    tSPNitscheInterface->set_property( tPropLeaderEMod, "Material", mtk::Leader_Follower::LEADER );
    tSPNitscheInterface->set_property( tPropFollowerEMod, "Material", mtk::Leader_Follower::FOLLOWER );

    // The affine comparison patch uses identical materials on both sides.
    if ( aPatchForces != nullptr )
    {
        tPropFollowerEMod->set_parameters( { { { 10.0 } } } );
    }

    // define the IWGs
    fem::IWG_Factory tIWGFactory;

    std::shared_ptr< fem::IWG > tIWG =
            tIWGFactory.create_IWG( aIWGType );

    tIWG->set_residual_dof_type( tDispDofTypes );

    tIWG->set_dof_type_list( tDispDofTypes, mtk::Leader_Follower::LEADER );
    tIWG->set_dof_type_list( tDispDofTypes, mtk::Leader_Follower::FOLLOWER );

    tIWG->set_constitutive_model( tCMLeaderStruct, "ElastLinIso", mtk::Leader_Follower::LEADER );
    tIWG->set_constitutive_model( tCMFollowerStruct, "ElastLinIso", mtk::Leader_Follower::FOLLOWER );

    tIWG->set_stabilization_parameter( tSPNitscheInterface, "NitscheInterface" );

    // create a dummy fem cluster and set it to the SP and to the IWG
    fem::Cluster* tCluster = new fem::Cluster();
    tSPNitscheInterface->set_cluster( tCluster );
    tIWG->set_cluster_pointer( tCluster );

    // init set info
    //------------------------------------------------------------------------------
    // set a fem set pointer
    MSI::Equation_Set* tSet = new fem::Set();
    static_cast< fem::Set* >( tSet )->set_set_type( fem::Element_Type::NONCONFORMAL_SIDESET );
    tIWG->set_set_pointer( static_cast< fem::Set* >( tSet ) );

    // set size for the set EqnObjDofTypeList
    tIWG->mSet->mUniqueDofTypeList.resize( 100, MSI::Dof_Type::END_ENUM );

    // set size and populate the set dof type map
    tIWG->mSet->mUniqueDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
    tIWG->mSet->mUniqueDofTypeMap( static_cast< int >( MSI::Dof_Type::UX ) ) = 0;

    // set size and populate the set leader dof type map
    tIWG->mSet->mLeaderDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
    tIWG->mSet->mLeaderDofTypeMap( static_cast< int >( MSI::Dof_Type::UX ) ) = 0;

    // set size and populate the set follower dof type map
    tIWG->mSet->mFollowerDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
    tIWG->mSet->mFollowerDofTypeMap( static_cast< int >( MSI::Dof_Type::UX ) ) = 0;

    // set parameter for gap computation
    tIWG->mUseDeformedGeometryForGap = aUseDeformedGeometryForGap;

    Matrix< DDRMat > tPenaltyOnly = { { aPurePenaltyFormulation ? 1.0 : 0.0 } };

    // set IWG parameters: friction coefficient, friction stiffness, penalty only flag, and debug flag
    tIWG->set_parameters( { { { aFrictionCoefficient } }, { { 2.0 } }, tPenaltyOnly, { { 0.0 } } } );

    // set error flag
    bool tPassedCheck = true;

    // The affine patch is set up in 2D only
    MORIS_ERROR( aPatchForces == nullptr || aSpaceDim == 2, "The contact patch is only defined in 2D." );

    for ( uint iSpaceDim = aSpaceDim; iSpaceDim <= aSpaceDim; iSpaceDim++ )
    {
        // create and set normal
        Matrix< DDRMat > tNormal( iSpaceDim, 1, 0.5 );
        tNormal = tNormal / norm( tNormal );
        tIWG->set_normal( tNormal );

        // set space dim for CM
        fem::Model_Type tFemModelType = fem::Model_Type::PLANE_STRAIN;

        tCMLeaderStruct->set_model_type( tFemModelType );
        tCMLeaderStruct->set_space_dim( iSpaceDim );

        tCMFollowerStruct->set_model_type( tFemModelType );
        tCMFollowerStruct->set_space_dim( iSpaceDim );

        tSPNitscheInterface->set_space_dim( iSpaceDim );

        // set geometry inputs
        //------------------------------------------------------------------------------
        // switch on space dimension
        switch ( iSpaceDim )
        {
            case 2:
            {
                // set geometry type of background and side
                tGeometryType     = mtk::Geometry_Type::QUAD;
                tSideGeometryType = mtk::Geometry_Type::LINE;
                break;
            }
            case 3:
            {
                // set geometry type
                tGeometryType     = mtk::Geometry_Type::HEX;
                tSideGeometryType = mtk::Geometry_Type::TRI;
                break;
            }
            default:
            {
                MORIS_ERROR( false, " QUAD or HEX only." );
                break;
            }
        }

        // loop on the field interpolation order
        // only up to quadratic checked for now
        for ( uint iInterpOrder = 1; iInterpOrder < ( aPatchForces != nullptr ? 2u : 3u ); iInterpOrder++ )
        {
            // create an interpolation order
            mtk::Interpolation_Order tGIInterpolationOrder = tInterpolationOrders( iInterpOrder - 1 );

            // set side interpolation order to linear if inconsistent deformed geometry is used
            mtk::Interpolation_Order tSideInterpolationOrder = tGIInterpolationOrder;

            // space and time geometry interpolators
            //------------------------------------------------------------------------------
            // create a space geometry interpolation rule (same for leader and follower)
            mtk::Interpolation_Rule tGIRule( tGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    tGIInterpolationOrder,
                    mtk::Interpolation_Type::CONSTANT,
                    mtk::Interpolation_Order::CONSTANT );

            mtk::Interpolation_Rule tSideGIRule(
                    tSideGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    tSideInterpolationOrder,
                    mtk::Interpolation_Type::CONSTANT,
                    mtk::Interpolation_Order::CONSTANT );

            // create a space time geometry interpolator
            Geometry_Interpolator tLeaderGI   = Geometry_Interpolator( tGIRule );
            Geometry_Interpolator tFollowerGI = Geometry_Interpolator( tGIRule );

            Geometry_Interpolator tLeaderSideGI   = Geometry_Interpolator( tSideGIRule, mtk::CellShape::GENERAL, true );
            Geometry_Interpolator tFollowerSideGI = Geometry_Interpolator( tSideGIRule, mtk::CellShape::GENERAL, true );

            Geometry_Interpolator tLeaderPreviousGI   = Geometry_Interpolator( tGIRule );
            Geometry_Interpolator tFollowerPreviousGI = Geometry_Interpolator( tGIRule );

            Geometry_Interpolator tLeaderPreviousSideGI   = Geometry_Interpolator( tSideGIRule, mtk::CellShape::GENERAL, true );
            Geometry_Interpolator tFollowerPreviousSideGI = Geometry_Interpolator( tSideGIRule, mtk::CellShape::GENERAL, true );

            // create time coeff tHat
            Matrix< DDRMat > tTHat         = { { 1.0 } };
            Matrix< DDRMat > tTHatPrevious = { { 0.0 } };

            Matrix< DDRMat > tLeaderXHat;
            Matrix< DDRMat > tFollowerXHat;

            Matrix< DDRMat > tLeaderSideNodesParam;
            Matrix< DDRMat > tFollowerSideNodesParam;

            Matrix< DDRMat > tLeaderDOFHatDisp;
            Matrix< DDRMat > tFollowerDOFHatDisp;

            Matrix< DDRMat > tLeaderPreviousDOFHatDisp;
            Matrix< DDRMat > tFollowerPreviousDOFHatDisp;

            Matrix< DDRMat > tIntegPoints;

            switch ( iSpaceDim )
            {
                case 2:
                {
                    tIntegPoints = { { 0.123 }, { 0.0 } };

                    switch ( iInterpOrder )
                    {
                        case 1:
                        {
                            tLeaderXHat = { { 0.0, 0.0 },
                                { 1.0, 0.0 },
                                { 1.0, 1.0 },
                                { 0.0, 1.0 } };

                            tFollowerXHat = tLeaderXHat;

                            tLeaderSideNodesParam   = { { -0.9, -0.3 }, { 0.8, -0.1 } };
                            tFollowerSideNodesParam = { { -0.8, 0.8 }, { 0.9, 0.5 } };

                            tLeaderDOFHatDisp   = { { -0.2, 0.1 }, { -0.1, 0.1 }, { -0.1, -0.9 }, { -0.2, 0.1 } };
                            tFollowerDOFHatDisp = { { 0.0, 0.0 }, { 0.0, 0.0 }, { 0.0, 0.5 }, { 0.0, 0.0 } };

                            real dux = 0.15;
                            real duy = 0.075;

                            tLeaderPreviousDOFHatDisp   = tLeaderDOFHatDisp;
                            tFollowerPreviousDOFHatDisp = tFollowerDOFHatDisp;

                            tLeaderPreviousDOFHatDisp( 2, 0 ) -= dux;
                            tLeaderPreviousDOFHatDisp( 0, 1 ) += duy;
                            for ( uint iRow = 0; iRow < tFollowerPreviousDOFHatDisp.n_rows(); ++iRow )
                            {
                                tFollowerPreviousDOFHatDisp( iRow, 1 ) += duy;
                            }
                            break;
                        }
                        case 2:
                        {
                            tLeaderXHat = {
                                { 0.0, 0.0 },
                                { 1.0, 0.0 },
                                { 1.0, 1.0 },
                                { 0.0, 1.0 },
                                { 0.5, 0.0 },
                                { 1.0, 0.5 },
                                { 0.5, 1.0 },
                                { 0.0, 0.5 },
                                { 0.5, 0.5 }
                            };

                            tFollowerXHat = tLeaderXHat;

                            tLeaderSideNodesParam   = { { -0.9, -0.3 }, { 0.8, -0.1 }, { 0.3, -0.1 } };
                            tFollowerSideNodesParam = { { -0.8, 0.8 }, { 0.9, 0.5 }, { 0.3, 0.7 } };

                            tLeaderDOFHatDisp = {
                                { -0.2, 0.1 },
                                { -0.1, 0.1 },
                                { -0.1, -0.9 },
                                { -0.2, 0.1 },
                                { -0.15, 0.1 },
                                { -0.1, -0.4 },
                                { -0.15, -0.4 },
                                { -0.175, 0.1 },
                                { -0.15, -0.1 }
                            };
                            tFollowerDOFHatDisp = {
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.5 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.25 },
                                { 0.0, 0.25 },
                                { 0.0, 0.0 },
                                { 0.0, 0.1 }
                            };
                            // for frictional contact
                            tLeaderPreviousDOFHatDisp = {
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 }
                            };
                            tFollowerPreviousDOFHatDisp = {
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 },
                                { 0.0, 0.0 }
                            };
                            break;
                        }
                        default:
                        {
                            MORIS_ERROR( false, "Interpolation order not implemented." );
                        }
                    }
                    break;
                }
                case 3:
                {
                    tIntegPoints = { { 0.33 }, { 0.33 }, { 0.0 } };

                    // Parametric coordinates of the hexahedron nodes: corners, then the
                    // edge, volume and face nodes of the quadratic element.
                    Matrix< DDRMat > tNodesParam = {
                        { -1.0, -1.0, -1.0 },
                        { 1.0, -1.0, -1.0 },
                        { 1.0, 1.0, -1.0 },
                        { -1.0, 1.0, -1.0 },
                        { -1.0, -1.0, 1.0 },
                        { 1.0, -1.0, 1.0 },
                        { 1.0, 1.0, 1.0 },
                        { -1.0, 1.0, 1.0 },
                        { 0.0, -1.0, -1.0 },
                        { 1.0, 0.0, -1.0 },
                        { 0.0, 1.0, -1.0 },
                        { -1.0, 0.0, -1.0 },
                        { -1.0, -1.0, 0.0 },
                        { 1.0, -1.0, 0.0 },
                        { 1.0, 1.0, 0.0 },
                        { -1.0, 1.0, 0.0 },
                        { 0.0, -1.0, 1.0 },
                        { 1.0, 0.0, 1.0 },
                        { 0.0, 1.0, 1.0 },
                        { -1.0, 0.0, 1.0 },
                        { 0.0, 0.0, 0.0 },
                        { 0.0, 0.0, -1.0 },
                        { 0.0, 0.0, 1.0 },
                        { -1.0, 0.0, 0.0 },
                        { 1.0, 0.0, 0.0 },
                        { 0.0, -1.0, 0.0 },
                        { 0.0, 1.0, 0.0 }
                    };

                    // The leader facet has an upward normal and lies above the follower
                    // facet, whose normal points down, so the two bodies penetrate.
                    tLeaderSideNodesParam   = { { -0.6, -0.5, 0.3 }, { 0.5, 0.2, 0.4 }, { -0.1, 0.6, 0.3 } };
                    tFollowerSideNodesParam = { { -0.7, -0.6, 0.0 }, { -0.1, 0.8, 0.1 }, { 0.7, 0.2, 0.0 } };

                    if ( iInterpOrder == 1 )
                    {
                        tNodesParam.resize( 8, 3 );
                    }
                    else
                    {
                        // Append the midpoints of the facet edges
                        for ( Matrix< DDRMat >* tSide : { &tLeaderSideNodesParam, &tFollowerSideNodesParam } )
                        {
                            tSide->resize( 6, 3 );
                            for ( uint iEdge = 0; iEdge < 3; iEdge++ )
                            {
                                for ( uint iDim = 0; iDim < 3; iDim++ )
                                {
                                    ( *tSide )( 3 + iEdge, iDim ) = 0.5 * ( ( *tSide )( iEdge, iDim ) + ( *tSide )( ( iEdge + 1 ) % 3, iDim ) );
                                }
                            }
                        }
                    }

                    // Unit cube with nonuniform displacements, which curve, tilt and stretch
                    // the facets; the previous displacements differ in all three directions.
                    const uint tNumNodes = tNodesParam.n_rows();
                    tLeaderXHat.set_size( tNumNodes, 3 );
                    tLeaderDOFHatDisp.set_size( tNumNodes, 3 );
                    tFollowerDOFHatDisp.set_size( tNumNodes, 3 );
                    tLeaderPreviousDOFHatDisp.set_size( tNumNodes, 3 );
                    tFollowerPreviousDOFHatDisp.set_size( tNumNodes, 3 );
                    for ( uint iNode = 0; iNode < tNumNodes; iNode++ )
                    {
                        const real tR = tNodesParam( iNode, 0 );
                        const real tS = tNodesParam( iNode, 1 );
                        const real tT = tNodesParam( iNode, 2 );
                        for ( uint iDim = 0; iDim < 3; iDim++ )
                        {
                            tLeaderXHat( iNode, iDim ) = 0.5 * ( 1.0 + tNodesParam( iNode, iDim ) );
                        }

                        tLeaderDOFHatDisp( iNode, 0 ) = 0.03 * tR - 0.02 * tS * tT + 0.01 * tS * tS;
                        tLeaderDOFHatDisp( iNode, 1 ) = 0.02 * tT + 0.03 * tR * tS - 0.01 * tR * tR;
                        tLeaderDOFHatDisp( iNode, 2 ) = -0.04 * tT + 0.03 * tR + 0.02 * tR * tS + 0.02 * tS * tS;

                        tFollowerDOFHatDisp( iNode, 0 ) = -0.02 * tR + 0.03 * tS;
                        tFollowerDOFHatDisp( iNode, 1 ) = 0.03 * tR * tT - 0.02 * tS + 0.01 * tR * tR;
                        tFollowerDOFHatDisp( iNode, 2 ) = 0.03 * tT - 0.02 * tS + 0.02 * tR * tS - 0.02 * tR * tR;

                        tLeaderPreviousDOFHatDisp( iNode, 0 ) = tLeaderDOFHatDisp( iNode, 0 ) - 0.06 + 0.01 * tS;
                        tLeaderPreviousDOFHatDisp( iNode, 1 ) = tLeaderDOFHatDisp( iNode, 1 ) + 0.03 * tR;
                        tLeaderPreviousDOFHatDisp( iNode, 2 ) = tLeaderDOFHatDisp( iNode, 2 ) + 0.02 * tT;

                        tFollowerPreviousDOFHatDisp( iNode, 0 ) = tFollowerDOFHatDisp( iNode, 0 ) + 0.02 * tR;
                        tFollowerPreviousDOFHatDisp( iNode, 1 ) = tFollowerDOFHatDisp( iNode, 1 ) + 0.05;
                        tFollowerPreviousDOFHatDisp( iNode, 2 ) = tFollowerDOFHatDisp( iNode, 2 ) - 0.01 * tS;
                    }
                    tFollowerXHat = tLeaderXHat;
                    break;
                }
                default:
                    MORIS_ERROR( false, "Space dimension not implemented." );
            }

            // set the coefficients xHat, tHat
            if ( aPatchForces != nullptr )
            {
                // Two matching Q1 blocks meet at y=0. A continuous affine
                // deformation compresses both blocks and changes their shear
                // strain while leaving the contact trace fixed at both times.
                // Hence the exact slip increment is zero even when traction changes.
                tLeaderXHat             = { { 0.0, 0.0 }, { 1.0, 0.0 }, { 1.0, 1.0 }, { 0.0, 1.0 } };
                tFollowerXHat           = { { 0.0, -1.0 }, { 1.0, -1.0 }, { 1.0, 0.0 }, { 0.0, 0.0 } };
                tLeaderSideNodesParam   = { { -1.0, -1.0 }, { 1.0, -1.0 } };
                tFollowerSideNodesParam = { { 1.0, 1.0 }, { -1.0, 1.0 } };

                tLeaderDOFHatDisp.set_size( 4, 2, 0.0 );
                tFollowerDOFHatDisp.set_size( 4, 2, 0.0 );
                tLeaderPreviousDOFHatDisp.set_size( 4, 2, 0.0 );
                tFollowerPreviousDOFHatDisp.set_size( 4, 2, 0.0 );
                for ( uint iNode = 0; iNode < 4; ++iNode )
                {
                    tLeaderDOFHatDisp( iNode, 0 )           = aCurrentShear * tLeaderXHat( iNode, 1 );
                    tFollowerDOFHatDisp( iNode, 0 )         = aCurrentShear * tFollowerXHat( iNode, 1 );
                    tLeaderPreviousDOFHatDisp( iNode, 0 )   = aPreviousShear * tLeaderXHat( iNode, 1 );
                    tFollowerPreviousDOFHatDisp( iNode, 0 ) = aPreviousShear * tFollowerXHat( iNode, 1 );
                    tLeaderDOFHatDisp( iNode, 1 )           = -aPatchCompression * tLeaderXHat( iNode, 1 );
                    tFollowerDOFHatDisp( iNode, 1 )         = -aPatchCompression * tFollowerXHat( iNode, 1 );
                    tLeaderPreviousDOFHatDisp( iNode, 1 )   = tLeaderDOFHatDisp( iNode, 1 );
                    tFollowerPreviousDOFHatDisp( iNode, 1 ) = tFollowerDOFHatDisp( iNode, 1 );
                }
            }

            tLeaderGI.set_coeff( tLeaderXHat, tTHat );
            tFollowerGI.set_coeff( tFollowerXHat, tTHat );

            tLeaderPreviousGI.set_coeff( tLeaderXHat, tTHatPrevious );
            tFollowerPreviousGI.set_coeff( tFollowerXHat, tTHatPrevious );

            // set the coefficients for the leader side geometry interpolators from parametric coordinates
            Matrix< DDRMat > tLeaderSideXHat( tLeaderSideNodesParam.n_rows(), iSpaceDim );

            for ( uint iNode = 0; iNode < tLeaderSideNodesParam.n_rows(); iNode++ )
            {
                tLeaderGI.set_space( trans( tLeaderSideNodesParam.get_row( iNode ) ) );
                tLeaderPreviousGI.set_space( trans( tLeaderSideNodesParam.get_row( iNode ) ) );

                tLeaderSideXHat.get_row( iNode ) = tLeaderGI.valx().matrix_data();
            }

            tLeaderSideGI.set_coeff( tLeaderSideXHat, tTHat );
            tLeaderSideGI.set_space_param_coeff( tLeaderSideNodesParam );
            tLeaderSideGI.set_time_param_coeff( tTHat );

            tLeaderPreviousSideGI.set_coeff( tLeaderSideXHat, tTHatPrevious );
            tLeaderPreviousSideGI.set_space_param_coeff( tLeaderSideNodesParam );
            tLeaderPreviousSideGI.set_time_param_coeff( tTHatPrevious );

            // set the coefficients for the follower side geometry interpolators from parametric coordinates
            Matrix< DDRMat > tFollowerSideXHat( tFollowerSideNodesParam.n_rows(), iSpaceDim );

            for ( uint iNode = 0; iNode < tFollowerSideNodesParam.n_rows(); iNode++ )
            {
                tFollowerGI.set_space( trans( tFollowerSideNodesParam.get_row( iNode ) ) );
                tFollowerPreviousGI.set_space( trans( tFollowerSideNodesParam.get_row( iNode ) ) );

                tFollowerSideXHat.get_row( iNode ) = tFollowerGI.valx().matrix_data();
            }

            tFollowerSideGI.set_coeff( tFollowerSideXHat, tTHat );
            tFollowerSideGI.set_space_param_coeff( tFollowerSideNodesParam );
            tFollowerSideGI.set_time_param_coeff( tTHat );

            tFollowerPreviousSideGI.set_coeff( tFollowerSideXHat, tTHatPrevious );
            tFollowerPreviousSideGI.set_space_param_coeff( tFollowerSideNodesParam );
            tFollowerPreviousSideGI.set_time_param_coeff( tTHatPrevious );

            // field interpolators
            //------------------------------------------------------------------------------
            // create an interpolation order
            mtk::Interpolation_Order tInterpolationOrder = tInterpolationOrders( iInterpOrder - 1 );

            // number of dof for interpolation order
            uint tNumCoeff = tNumCoeffs( iSpaceDim - 2, iInterpOrder - 1 );

            // get number of dof per type
            int tNumDofDisp = tNumCoeff * iSpaceDim;

            // create a space time interpolation rule
            mtk::Interpolation_Rule tFIRule( tGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    tInterpolationOrder,
                    mtk::Interpolation_Type::CONSTANT,
                    mtk::Interpolation_Order::CONSTANT );

            // create a cell of field interpolators for IWG - Leader
            Vector< Field_Interpolator* > tLeaderFIs( tDispDofTypes.size() );

            // create the field interpolator displacement
            tLeaderFIs( 0 ) = new Field_Interpolator( iSpaceDim, tFIRule, &tLeaderGI, tDispDofTypes( 0 ) );
            tLeaderFIs( 0 )->set_coeff( tLeaderDOFHatDisp );

            // create a cell of field interpolators for IWG - Follower
            Vector< Field_Interpolator* > tFollowerFIs( tDispDofTypes.size() );

            // create the field interpolator displacement
            tFollowerFIs( 0 ) = new Field_Interpolator( iSpaceDim, tFIRule, &tFollowerGI, tDispDofTypes( 0 ) );
            tFollowerFIs( 0 )->set_coeff( tFollowerDOFHatDisp );

            // create a cell of field interpolators for IWG - Leader previous time step
            Vector< Field_Interpolator* > tLeaderPreviousFIs( tDispDofTypes.size() );

            // create the field interpolator displacement
            tLeaderPreviousFIs( 0 ) = new Field_Interpolator( iSpaceDim, tFIRule, &tLeaderGI, tDispDofTypes( 0 ) );
            tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatDisp );

            // create a cell of field interpolators for IWG - Follower previous time step
            Vector< Field_Interpolator* > tFollowerPreviousFIs( tDispDofTypes.size() );

            // create the field interpolator displacement
            tFollowerPreviousFIs( 0 ) = new Field_Interpolator( iSpaceDim, tFIRule, &tFollowerGI, tDispDofTypes( 0 ) );
            tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatDisp );

            // set size and fill the set residual assembly map
            tIWG->mSet->mResDofAssemblyMap.resize( 2 * tDispDofTypes.size() );
            tIWG->mSet->mResDofAssemblyMap( 0 ) = { { 0, tNumDofDisp - 1 } };
            tIWG->mSet->mResDofAssemblyMap( 1 ) = { { tNumDofDisp, 2 * tNumDofDisp - 1 } };

            // set size and fill the set jacobian assembly map
            Matrix< DDSMat > tJacAssembly = {
                { 0, tNumDofDisp - 1 },
                { tNumDofDisp, 2 * tNumDofDisp - 1 }
            };
            tIWG->mSet->mJacDofAssemblyMap.resize( 2 );
            tIWG->mSet->mJacDofAssemblyMap( 0 ) = tJacAssembly;
            tIWG->mSet->mJacDofAssemblyMap( 1 ) = tJacAssembly;

            // set size and init the set residual and jacobian
            tIWG->mSet->mResidual.resize( 1 );
            tIWG->mSet->mResidual( 0 ).set_size( 2 * tNumDofDisp, 1, 0.0 );
            tIWG->mSet->mJacobian.set_size( 2 * tNumDofDisp, 2 * tNumDofDisp, 0.0 );

            // build global dof type list
            tIWG->get_global_dof_type_list();

            // populate the requested leader dof type
            tIWG->mRequestedLeaderGlobalDofTypes   = tDispDofTypes;
            tIWG->mRequestedFollowerGlobalDofTypes = tDispDofTypes;

            // create a field interpolator manager
            Vector< Vector< enum gen::PDV_Type > >   tDummyDv;
            Vector< Vector< enum mtk::Field_Type > > tDummyField;

            Field_Interpolator_Manager tLeaderFIManager( tDispDofTypes, tDummyDv, tDummyField, tSet );
            Field_Interpolator_Manager tFollowerFIManager( tDispDofTypes, tDummyDv, tDummyField, tSet );

            // populate the field interpolator manager
            tLeaderFIManager.mFI                       = tLeaderFIs;
            tLeaderFIManager.mIPGeometryInterpolator   = &tLeaderGI;
            tLeaderFIManager.mIGGeometryInterpolator   = &tLeaderSideGI;
            tFollowerFIManager.mFI                     = tFollowerFIs;
            tFollowerFIManager.mIPGeometryInterpolator = &tFollowerGI;
            tFollowerFIManager.mIGGeometryInterpolator = &tFollowerSideGI;

            // create a field interpolator manager for previous time step
            Field_Interpolator_Manager tLeaderPreviousFIManager( tDispDofTypes, tDummyDv, tDummyField, tSet );
            Field_Interpolator_Manager tFollowerPreviousFIManager( tDispDofTypes, tDummyDv, tDummyField, tSet );

            // populate the field interpolator manager
            tLeaderPreviousFIManager.mFI                       = tLeaderPreviousFIs;
            tLeaderPreviousFIManager.mIPGeometryInterpolator   = &tLeaderPreviousGI;
            tLeaderPreviousFIManager.mIGGeometryInterpolator   = &tLeaderPreviousSideGI;
            tFollowerPreviousFIManager.mFI                     = tFollowerPreviousFIs;
            tFollowerPreviousFIManager.mIPGeometryInterpolator = &tFollowerPreviousGI;
            tFollowerPreviousFIManager.mIGGeometryInterpolator = &tFollowerPreviousSideGI;

            // update field interpolator managers
            tIWG->mSet->mLeaderFIManager   = &tLeaderFIManager;
            tIWG->mSet->mFollowerFIManager = &tFollowerFIManager;

            tIWG->mLeaderFIManager   = &tLeaderFIManager;
            tIWG->mFollowerFIManager = &tFollowerFIManager;

            tIWG->mSet->mLeaderPreviousFIManager   = &tLeaderPreviousFIManager;
            tIWG->mSet->mFollowerPreviousFIManager = &tFollowerPreviousFIManager;

            tIWG->mLeaderPreviousFIManager   = &tLeaderPreviousFIManager;
            tIWG->mFollowerPreviousFIManager = &tFollowerPreviousFIManager;

            // set IWG field interpolator manager
            tIWG->set_field_interpolator_manager( &tLeaderFIManager, mtk::Leader_Follower::LEADER );
            tIWG->set_field_interpolator_manager( &tFollowerFIManager, mtk::Leader_Follower::FOLLOWER );

            tIWG->set_field_interpolator_manager_previous_time( &tLeaderPreviousFIManager, mtk::Leader_Follower::LEADER );
            tIWG->set_field_interpolator_manager_previous_time( &tFollowerPreviousFIManager, mtk::Leader_Follower::FOLLOWER );

            // loop over integration points
            uint tNumGPs = tIntegPoints.n_cols();

            for ( uint iGP = 0; iGP < tNumGPs; iGP++ )
            {
                // reset IWG evaluation flags
                tIWG->reset_eval_flags();

                // create evaluation point xi, tau
                Matrix< DDRMat > tParamPointLeader = tIntegPoints.get_column( iGP );

                // set integration point on follower side
                tIWG->mSet->mLeaderFIManager->set_space_time_from_local_IG_point( tParamPointLeader );
                tIWG->mSet->mLeaderPreviousFIManager->set_space_time_from_local_IG_point( tParamPointLeader );    // for frictional contact

                Matrix< DDRMat > tParamPointfollower = tIWG->remap_nonconformal_rays(
                        tIWG->mUseDeformedGeometryForGap,
                        tDispDofTypes( 0 ),
                        tIWG->mSet->mLeaderFIManager,
                        tIWG->mSet->mFollowerFIManager,
                        tIWG->mSet->mLeaderPreviousFIManager,
                        tIWG->mSet->mFollowerPreviousFIManager,
                        tIWG->mGapData );

                tIWG->mSet->mFollowerFIManager->set_space_time_from_local_IG_point( tParamPointfollower );
                tIWG->mSet->mFollowerPreviousFIManager->set_space_time_from_local_IG_point( tParamPointfollower );    // for frictional contact

                tIWG->reset_eval_flags();

                // check evaluation of the residual for IWG
                //------------------------------------------------------------------------------
                // reset residual
                tIWG->mSet->mResidual( 0 )
                        .fill( 0.0 );

                // compute residual
                tIWG->compute_residual( 1.0 );

                // Residual assembly must not allocate or evaluate geometry Hessians,
                // including frictional cases with previous-time interpolators.
                if ( aUseDeformedGeometryForGap )
                {
                    REQUIRE_FALSE( tIWG->mGapData->mHasSecondOrderDerivatives );
                    REQUIRE( tIWG->mGapData->mdGap2du2.numel() == 0 );
                    REQUIRE( tIWG->mGapData->mLeaderdNormal2du2.numel() == 0 );
                }

                // The 3D facets must penetrate and slide, so that no contact term is idle.
                if ( iSpaceDim == 3 )
                {
                    REQUIRE( tIWG->mGapData->mGap < -0.01 );
                    REQUIRE( ( aFrictionCoefficient <= 0.0 || norm( tIWG->mGapData->mLeaderTangentVelocity ) > 0.01 ) );
                }

                if ( aPatchForces != nullptr )
                {
                    REQUIRE( std::abs( tIWG->mGapData->mGap ) < 1.0e-12 );
                    REQUIRE( norm( tIWG->mGapData->mLeaderTangentVelocity ) < 1.0e-12 );

                    real tLeaderForce   = 0.0;
                    real tFollowerForce = 0.0;
                    for ( uint iNode = 0; iNode < 4; ++iNode )
                    {
                        tLeaderForce += tIWG->mSet->mResidual( 0 )( iNode );
                        tFollowerForce += tIWG->mSet->mResidual( 0 )( tNumDofDisp + iNode );
                    }
                    aPatchForces->push_back( tLeaderForce );
                    REQUIRE( std::abs( tLeaderForce + tFollowerForce ) < 1.0e-12 );
                }

                // check evaluation of the jacobian by FD
                //------------------------------------------------------------------------------
                // reset jacobian
                tIWG->mSet->mJacobian.fill( 0.0 );

                // compute jacobian
                tIWG->compute_jacobian( 1.0 );

                // Mlika upgrades the residual cache; Seitz's tangent requires
                // only first derivatives and keeps the quadratic buffers empty.
                if ( aUseDeformedGeometryForGap )
                {
                    const bool tNeedsHessians = dynamic_cast< IWG_Isotropic_Struc_Nonlinear_Contact_Mlika* >( tIWG.get() ) != nullptr;
                    REQUIRE( tIWG->mGapData->mHasSecondOrderDerivatives == tNeedsHessians );
                }

                // save analytic jacobian
                Matrix< DDRMat > tJacobian = tIWG->mSet->mJacobian;

                // save analytic jacobian
                Matrix< DDRMat > tJacobianPrevious;

                // compute jacobian wrt previous time step for frictional contact
                if ( aFrictionCoefficient > 0.0 )
                {
                    // reset jacobian
                    tIWG->mSet->mJacobian.fill( 0.0 );

                    // compute jacobina wrt previous time step
                    tIWG->compute_jacobian_previous( 1.0 );

                    // save analytic jacobian
                    tJacobianPrevious = tIWG->mSet->mJacobian;

                    // Friction depends on the slip and thus on the previous displacements
                    // unless contact is switched off by a negative Nitsche parameter.
                    if ( iSpaceDim == 3 )
                    {
                        REQUIRE( ( norm( tJacobianPrevious ) > 0.0 ) == ( aNitscheParameter > 0.0 ) );
                    }
                }

                if ( aPatchForces != nullptr && aPatchCompression == 0.0
                        && aCurrentShear == 0.0 && aPreviousShear == 0.0 )
                {
                    // The unloaded origin is nonsmooth. Check the selected
                    // generalized Jacobians without comparing to a central FD
                    // that crosses both contact and stick/slip switches.
                    CHECK( norm( tIWG->mSet->mResidual( 0 ) ) < 1.0e-12 );
                    CHECK( std::isfinite( norm( tJacobian ) ) );
                    CHECK( std::isfinite( norm( tJacobianPrevious ) ) );

                    tIWG->mSet->mLeaderFIManager           = nullptr;
                    tIWG->mSet->mFollowerFIManager         = nullptr;
                    tIWG->mSet->mLeaderPreviousFIManager   = nullptr;
                    tIWG->mSet->mFollowerPreviousFIManager = nullptr;
                    delete tSet;
                    delete tCluster;
                    return;
                }

                // init the jacobian for IWG and FD evaluation
                Matrix< DDRMat > tJacobianFD( 2 * tNumDofDisp, 2 * tNumDofDisp, 0.0 );
                tIWG->mSet->mJacobian.fill( 0.0 );

                // FD wrt displacements on leader side
                uint tCounter = 0;
                for ( uint idir = 0; idir < tLeaderDOFHatDisp.n_cols(); idir++ )
                {
                    for ( uint in = 0; in < tLeaderDOFHatDisp.n_rows(); in++ )
                    {
                        tLeaderDOFHatDisp( in, idir ) += tPerturbation;
                        tLeaderFIs( 0 )->set_coeff( tLeaderDOFHatDisp );

                        tIWG->reset_eval_flags();
                        tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                        tIWG->compute_residual( 1.0 );

                        tJacobianFD.get_column( tCounter ) = 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                        tLeaderDOFHatDisp( in, idir ) -= 2.0 * tPerturbation;
                        tLeaderFIs( 0 )->set_coeff( tLeaderDOFHatDisp );

                        tIWG->reset_eval_flags();
                        tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                        tIWG->compute_residual( 1.0 );

                        tJacobianFD.get_column( tCounter ) -= 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                        tLeaderDOFHatDisp( in, idir ) += tPerturbation;
                        tCounter++;
                    }
                }

                // reset the leader dof hat displacement
                tLeaderFIs( 0 )->set_coeff( tLeaderDOFHatDisp );

                // FD wrt displacements on follower side
                for ( uint idir = 0; idir < tFollowerDOFHatDisp.n_cols(); idir++ )
                {
                    for ( uint in = 0; in < tFollowerDOFHatDisp.n_rows(); in++ )
                    {
                        tFollowerDOFHatDisp( in, idir ) += tPerturbation;
                        tFollowerFIs( 0 )->set_coeff( tFollowerDOFHatDisp );

                        tIWG->reset_eval_flags();
                        tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                        tIWG->compute_residual( 1.0 );

                        tJacobianFD.get_column( tCounter ) = 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                        tFollowerDOFHatDisp( in, idir ) -= 2.0 * tPerturbation;
                        tFollowerFIs( 0 )->set_coeff( tFollowerDOFHatDisp );

                        tIWG->reset_eval_flags();
                        tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                        tIWG->compute_residual( 1.0 );

                        tJacobianFD.get_column( tCounter ) -= 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                        tFollowerDOFHatDisp( in, idir ) += tPerturbation;
                        tCounter++;
                    }
                }

                // reset the follower dof hat displacement
                tFollowerFIs( 0 )->set_coeff( tFollowerDOFHatDisp );
                tIWG->reset_eval_flags();

                real errorNorm = norm( tJacobian - tJacobianFD ) / norm( tJacobianFD );

                if ( errorNorm > tEpsilon )
                {
                    tPassedCheck = false;
                    fprintf( stdout, "Jacobian relative error norm = %e\n", errorNorm );
                    print( tJacobian, "AnalyticalJacobian" );
                    print( tJacobianFD, "FDJacobian" );
                    print( tJacobian - tJacobianFD, "Jacobian error" );
                }

                // check jacobian by FD with standard method
                bool tCheckJacobian = tIWG->check_jacobian( tPerturbation,
                        tEpsilon,
                        1.0,
                        tJacobian,
                        tJacobianFD,
                        true,
                        true );

                if ( !tCheckJacobian )
                {
                    tPassedCheck = false;

                    errorNorm = norm( tJacobian - tJacobianFD ) / norm( tJacobianFD );
                    fprintf( stdout, "Jacobian relative error norm = %e\n", errorNorm );
                    print( tJacobian, "AnalyticalJacobian" );
                    print( tJacobianFD, "FDJacobian" );
                    print( tJacobian - tJacobianFD, "Jacobian error" );
                }

                // For friction only: Finite difference wrt to previous time step
                if ( aFrictionCoefficient > 0.0 )
                {
                    // FD wrt displacements on leader side
                    tCounter = 0;
                    for ( uint idir = 0; idir < tLeaderPreviousDOFHatDisp.n_cols(); idir++ )
                    {
                        for ( uint in = 0; in < tLeaderPreviousDOFHatDisp.n_rows(); in++ )
                        {
                            tLeaderPreviousDOFHatDisp( in, idir ) += tPerturbation;
                            tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatDisp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) = 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tLeaderPreviousDOFHatDisp( in, idir ) -= 2.0 * tPerturbation;
                            tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatDisp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) -= 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tLeaderPreviousDOFHatDisp( in, idir ) += tPerturbation;
                            tCounter++;
                        }
                    }
                    // reset the leader dof hat displacement
                    tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatDisp );

                    // FD wrt displacements on follower side
                    for ( uint idir = 0; idir < tFollowerPreviousDOFHatDisp.n_cols(); idir++ )
                    {
                        for ( uint in = 0; in < tFollowerPreviousDOFHatDisp.n_rows(); in++ )
                        {
                            tFollowerPreviousDOFHatDisp( in, idir ) += tPerturbation;
                            tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatDisp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) = 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tFollowerPreviousDOFHatDisp( in, idir ) -= 2.0 * tPerturbation;
                            tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatDisp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) -= 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tFollowerPreviousDOFHatDisp( in, idir ) += tPerturbation;
                            tCounter++;
                        }
                    }

                    // reset the follower dof hat displacement
                    tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatDisp );

                    tIWG->reset_eval_flags();

                    errorNorm = norm( tJacobianPrevious - tJacobianFD ) / ( norm( tJacobianFD ) + MORIS_REAL_EPS );

                    real tAbsoluteErrorNorm = norm( tJacobianPrevious - tJacobianFD );

                    if ( errorNorm > tEpsilon && tAbsoluteErrorNorm > 0.1 * tEpsilon )
                    {
                        tPassedCheck = false;
                        fprintf( stdout, "Jacobian wrt previous time relative error norm = %e\n", errorNorm );
                        print( tJacobianPrevious, "AnalyticalJacobian" );
                        print( tJacobianFD, "FDJacobian" );
                        print( tJacobianPrevious - tJacobianFD, "Jacobian error" );
                    }
                }
                // The stack managers own the FIs; the set only borrows managers.
                tIWG->mSet->mLeaderFIManager           = nullptr;
                tIWG->mSet->mFollowerFIManager         = nullptr;
                tIWG->mSet->mLeaderPreviousFIManager   = nullptr;
                tIWG->mSet->mFollowerPreviousFIManager = nullptr;

                // clean up local, non-owning FI vectors
                tLeaderFIs.clear();
                tFollowerFIs.clear();

                // check if the test passed
                REQUIRE( tPassedCheck );
                REQUIRE( tCheckJacobian );
            }
        }
    }
    delete tSet;
    delete tCluster;
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Linear_Contact_Nitsche_Unbiased_SYM", "[moris],[fem],[IWG_Struc_Linear_Contact_Nitsche_Unbiased_SYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_LINEAR_CONTACT_NORMAL_SYMMETRIC_NITSCHE_UNBIASED,
            // fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            fem::Constitutive_Type::STRUC_LIN_ISO,
            10.0,
            false,      // compute gap on deformed configuration
            false );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_LINEAR_CONTACT_NORMAL_SYMMETRIC_NITSCHE_UNBIASED,
            // fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            fem::Constitutive_Type::STRUC_LIN_ISO,
            0.01,
            false,      // compute gap on deformed configuration
            false );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_SYM", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_SYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            0.01,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_UNSYM", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_UNSYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_UNSYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_UNSYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,      // negative to trigger non-contact condition
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_NEUTRAL", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_NEUTRAL]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            0.01,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_PenOnly", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_MLIKA_PenOnly]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,      // compute gap on deformed configuration
            true );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,     // negative penalty used to trigger non-contact condition
            true,      // compute gap on deformed configuration
            true );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_SVK_MLIKA_SYM", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_SVK_MLIKA_SYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF,
            0.01,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_Linearelastic_MLIKA_SYM", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_Linearelastic_MLIKA_SYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_LINEAR_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_LIN_ISO,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_LINEAR_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_LIN_ISO,
            0.01,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_UNSYM", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_UNSYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,      // negative to trigger non-contact condition
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact and friction - stick regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,      // compute gap on deformed configuration
            false,     // pure penalty formulation
            15.0 );    // friction coefficient

    // check with contact and friction - slip regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,        // negative to trigger non-contact condition
            true,        // compute gap on deformed configuration
            false,       // pure penalty formulation
            0.0015 );    // friction coefficient);

    // check with contact and friction - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,    // negative to trigger non-contact condition
            true,     // compute gap on deformed configuration
            false,    // pure penalty formulation
            1.0 );    // friction coefficient);
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_NEUTRAL", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_NEUTRAL]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,      // negative to trigger non-contact condition
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact and friction - stick regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,      // compute gap on deformed configuration
            false,     // pure penalty formulation
            15.0 );    // friction coefficient

    // check with contact and friction - slip regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,        // negative to trigger non-contact condition
            true,        // compute gap on deformed configuration
            false,       // pure penalty formulation
            0.0015 );    // friction coefficient);

    // check with contact and friction - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,    // negative to trigger non-contact condition
            true,     // compute gap on deformed configuration
            false,    // pure penalty formulation
            1.0 );    // friction coefficient);
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_SYM", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_SYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,      // negative to trigger non-contact condition
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact and friction - stick regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,      // compute gap on deformed configuration
            false,     // pure penalty formulation
            15.0 );    // friction coefficient

    // check with contact and friction - slip regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,        // negative to trigger non-contact condition
            true,        // compute gap on deformed configuration
            false,       // pure penalty formulation
            0.0015 );    // friction coefficient);

    // check with contact and friction - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,    // negative to trigger non-contact condition
            true,     // compute gap on deformed configuration
            false,    // pure penalty formulation
            1.0 );    // friction coefficient);
}
//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_SVK_SEITZ_SYM", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_SVK_SEITZ_SYM]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF,
            10.0,
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF,
            -10.0,      // negative to trigger non-contact condition
            true,       // compute gap on deformed configuration
            false );    // pure penalty formulation

    // check with contact and friction - stick regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF,
            10.0,
            true,      // compute gap on deformed configuration
            false,     // pure penalty formulation
            15.0 );    // friction coefficient

    // check with contact and friction - slip regime
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF,
            10.0,        // negative to trigger non-contact condition
            true,        // compute gap on deformed configuration
            false,       // pure penalty formulation
            0.0015 );    // friction coefficient);

    // check with contact and friction - no contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF,
            -10.0,    // negative to trigger non-contact condition
            true,     // compute gap on deformed configuration
            false,    // pure penalty formulation
            1.0 );    // friction coefficient);
}

//----------------------------------------------------------------------------------------------------------------------------

TEST_CASE( "IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_PenOnly", "[moris],[fem],[IWG_Struc_Nonlinear_Contact_Nitsche_NEOHOOK_SEITZ_PenOnly]" )
{
    // check with contact
    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            10.0,
            true,      // compute gap on deformed configuration
            true );    // pure penalty formulation

    Test_IWG_Struc_Nonlinear_Contact_Nitsche(
            IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
            fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
            -10.0,     // negative penalty used to trigger non-contact condition
            true,      // compute gap on deformed configuration
            true );    // pure penalty formulation
}

//----------------------------------------------------------------------------------------------------------------------------

namespace
{
    template< typename Contact_IWG >
    void check_contact_parameter_replacement( real aFrictionCoefficient = 0.2 )
    {
        for ( sint tTheta : { -1, 0, 1 } )
        {
            Contact_IWG tIWG( tTheta );
            CHECK( tIWG.mTheta == tTheta );
            CHECK( tIWG.mTractionScaling == 1.0 );

            // Repeated updates must be independent of prior penalty-only flags.
            // In particular, neutral Nitsche restores traction scaling despite
            // sharing theta=0 with penalty-only; unsymmetric restores theta=-1.
            for ( real tPenaltyOnly : { 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0 } )
            {
                INFO( "Constructor theta=" << tTheta << " penalty-only=" << tPenaltyOnly );
                tIWG.set_parameters( { { { aFrictionCoefficient } }, { { 2.0 } }, { { tPenaltyOnly } }, { { 0.0 } } } );

                if ( tPenaltyOnly > 0.5 )
                {
                    CHECK( tIWG.mTheta == 0 );
                    CHECK( tIWG.mTractionScaling == 0.0 );
                }
                else
                {
                    CHECK( tIWG.mTheta == tTheta );
                    CHECK( tIWG.mTractionScaling == 1.0 );
                }
            }
        }
    }
}    // namespace

TEST_CASE( "Seitz contact parameter replacement restores Nitsche mode", "[fem][ContactParameterReset]" )
{
    // A reused Seitz IWG must recover its symmetric, neutral or unsymmetric
    // Nitsche formulation after penalty-only mode, including repeated toggles.
    check_contact_parameter_replacement< IWG_Isotropic_Struc_Nonlinear_Contact_Seitz >();
}

TEST_CASE( "Mlika contact parameter replacement restores Nitsche mode", "[fem][ContactParameterReset]" )
{
    // Mlika has the same mode-switching contract as Seitz. Cover all constructor
    // variants with frictionless input and repeated penalty-only toggles.
    check_contact_parameter_replacement< IWG_Isotropic_Struc_Nonlinear_Contact_Mlika >( -1.0 );
}


TEST_CASE( "Seitz current traction Jacobians", "[moris],[fem],[SeitzTraction]" )
{
    // Exercise current and previous-slab Jacobians for both elastic models,
    // all Nitsche variants, and sticking, sliding, open and frictionless contact.
    for ( auto tModel : { Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
                  Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF } )
    {
        for ( auto tType : { IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
                      IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
                      IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC } )
        {
            CAPTURE( static_cast< int >( tModel ), static_cast< int >( tType ) );
            for ( real tFriction : { -1.0, 15.0, 0.0015 } )
            {
                CAPTURE( tFriction );
                Test_IWG_Struc_Nonlinear_Contact_Nitsche( tType, tModel, 10.0, true, false, tFriction );
            }
            Test_IWG_Struc_Nonlinear_Contact_Nitsche( tType, tModel, -10.0, true, false, 1.0 );
            Test_IWG_Struc_Nonlinear_Contact_Nitsche( tType, tModel, 10.0, true, true, 1.0 );
        }
    }
}

TEST_CASE( "Contact Jacobians in 3D", "[moris],[fem],[Contact3D]" )
{
    const auto tCheck = []( IWG_Type tType, Constitutive_Type tModel, real tNitsche, bool tPenaltyOnly, real tFriction ) {
        CAPTURE( static_cast< int >( tType ), static_cast< int >( tModel ), tNitsche, tPenaltyOnly, tFriction );
        Test_IWG_Struc_Nonlinear_Contact_Nitsche( tType, tModel, tNitsche, true, tPenaltyOnly, tFriction, nullptr, 0.0, 0.0, 0.0, 3 );
    };
    const auto tNeoHookean = Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS;
    const auto tVenant     = Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF;

    SECTION( "Seitz" )
    {
        // Frictionless, sticking, sliding, open and penalty-only contact
        const auto tType = GENERATE( IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
                IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
                IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC );
        for ( real tFriction : { -1.0, 15.0, 0.0015 } )
        {
            tCheck( tType, tNeoHookean, 10.0, false, tFriction );
        }
        tCheck( tType, tNeoHookean, -10.0, false, 1.0 );
        tCheck( tType, tNeoHookean, 10.0, true, 1.0 );
        tCheck( tType, tVenant, 10.0, false, 15.0 );
        tCheck( tType, tVenant, 10.0, false, 0.0015 );
    }

    SECTION( "Mlika" )
    {
        const auto tType = GENERATE( IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL,
                IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_SYMMETRIC,
                IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_UNSYMMETRIC );
        tCheck( tType, tNeoHookean, 10.0, false, -1.0 );
        tCheck( tType, tNeoHookean, -10.0, false, -1.0 );
    }
}

TEST_CASE( "Seitz changing traction at a sticking interface", "[moris],[fem],[SeitzTraction],[SeitzStickPatch]" )
{
    // An affine compressed two-block patch has exactly zero interfacial slip
    // during loading, unloading and reversal. In the neutral variant, partition
    // of unity gives the contact force directly, without test-traction terms.
    // The independent reference is PK1_xy=G*kappa for the neo-Hookean model;
    // the 1/2 factor is MORIS's one-sided integration weight (unit aWStar).
    const real tShearModulus = 10.0 / ( 2.0 * 1.3 );
    for ( real tPreviousShear : { 0.0, 0.004, 0.01, -0.004 } )
    {
        for ( real tCurrentShear : { 0.01, -0.01 } )
        {
            CAPTURE( tPreviousShear, tCurrentShear );
            Vector< real > tCurrentForces;
            Test_IWG_Struc_Nonlinear_Contact_Nitsche(
                    IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
                    Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
                    10.0,
                    true,
                    false,
                    1.0,
                    &tCurrentForces,
                    tCurrentShear,
                    tPreviousShear );

            REQUIRE( tCurrentForces.size() == 1 );
            CHECK( tCurrentForces( 0 ) == Approx( 0.5 * tShearModulus * tCurrentShear ).margin( 1.0e-11 ) );
        }
    }
}

TEST_CASE( "Mlika rejects frictional parameters", "[fem][MlikaFrictionless]" )
{
    // Preserve zero/negative frictionless input markers and the existing layout.
    // A positive coefficient must fail before altering a valid configuration.
    for ( sint tTheta : { -1, 0, 1 } )
    {
        IWG_Isotropic_Struc_Nonlinear_Contact_Mlika tIWG( tTheta );
        for ( real tMarker : { -1.0, 0.0 } )
        {
            tIWG.set_parameters( { { { tMarker } }, { { 2.0 } }, { { 0.0 } }, { { 0.0 } } } );
            for ( real tUnsupported : { 0.2, std::numeric_limits< real >::infinity(), std::numeric_limits< real >::quiet_NaN() } )
            {
                CHECK_THROWS_WITH( tIWG.set_parameters( { { { tUnsupported } }, { { 2.0 } }, { { 1.0 } }, { { 0.0 } } } ),
                        Catch::Contains( "Mlika contact is frictionless" ) );
                CHECK( tIWG.mParameters( 0 )( 0 ) == tMarker );
                CHECK( tIWG.mTheta == tTheta );
                CHECK( tIWG.mTractionScaling == 1.0 );
            }
        }
    }
}

TEST_CASE( "Seitz unloaded Coulomb origin is finite", "[fem][SeitzCoulombOrigin]" )
{
    // Zero gap, zero pressure and zero shear must yield zero residual and
    // finite current/previous generalized tangents when friction is enabled.
    for ( auto tModel : { Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS,
                  Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF } )
    {
        for ( auto tType : { IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL,
                      IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC,
                      IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC } )
        {
            Vector< real > tForces;
            Test_IWG_Struc_Nonlinear_Contact_Nitsche( tType, tModel, 10.0, true, false, 0.3, &tForces, 0.0, 0.0, 0.0 );
            REQUIRE( tForces.size() == 1 );
            CHECK( tForces( 0 ) == Approx( 0.0 ).margin( 1e-12 ) );
        }
    }
}

/* END_TEST_CASE */
