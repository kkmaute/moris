/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_FEM_IWG_Diffusion_Interface.cpp
 *
 */

#include <string>
#include "fn_trans.hpp"
#include <catch.hpp>
#include "assert.hpp"

#define protected public
#define private public
// FEM//INT//src
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_IWG.hpp"
#include "cl_FEM_Set.hpp"
#include "cl_FEM_Cluster.hpp"
#undef protected
#undef private
// MTK/src
#include "cl_MTK_Enums.hpp"
// FEM//INT//src
#include "cl_FEM_Enums.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Property.hpp"
#include "cl_FEM_IWG_Factory.hpp"
#include "cl_FEM_CM_Factory.hpp"
#include "cl_FEM_SP_Factory.hpp"
#include "FEM_Test_Proxy/cl_FEM_Inputs_for_Diffusion_UT.cpp"
// LINALG/src
#include "op_equal_equal.hpp"
#include "fn_norm.hpp"
#include "fn_frobenius_norm.hpp"
#include <cmath>

using namespace moris;
using namespace fem;

void UT_IWG_Diff_Interface_Core( enum fem::IWG_Type tIWGType )
{
    // define an epsilon environment
    real tEpsilon = 1E-5;

    // define a perturbation relative size
    real tPerturbation = 1E-6;

    // flag to check previous jacobian in case interface is time dependent (experimental)
    bool tCheckPreviousJacobian = false;

    // init geometry inputs
    //------------------------------------------------------------------------------
    // create geometry type
    mtk::Geometry_Type tGeometryType = mtk::Geometry_Type::UNDEFINED;

    // create space coeff xHat
    Matrix< DDRMat > tXHat;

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
    Matrix< DDRMat > tNumCoeffs = { { 8, 18, 32 }, { 16, 54, 128 } };

    // dof type list
    Vector< Vector< MSI::Dof_Type > > tTempDofTypes = { { MSI::Dof_Type::TEMP } };

    // init IWG
    //------------------------------------------------------------------------------
    // create the properties
    std::shared_ptr< fem::Property > tPropLeaderConductivity = std::make_shared< fem::Property >();
    tPropLeaderConductivity->set_parameters( { { { 1.0 } } } );
    tPropLeaderConductivity->set_val_function( tConstValFunc_Diff );
    //            tPropLeaderConductivity->set_dof_type_list( { tTempDofTypes } );
    //            tPropLeaderConductivity->set_val_function( tTEMPFIValFunc_Diff );
    //            tPropLeaderConductivity->set_dof_derivative_functions( { tTEMPFIDerFunc_Diff } );

    std::shared_ptr< fem::Property > tPropFollowerConductivity = std::make_shared< fem::Property >();
    tPropFollowerConductivity->set_parameters( { { { 5.0 } } } );
    tPropFollowerConductivity->set_val_function( tConstValFunc_Diff );
    //            tPropFollowerConductivity->set_dof_type_list( { tTempDofTypes } );
    //            tPropFollowerConductivity->set_val_function( tTEMPFIValFunc_Diff );
    //            tPropFollowerConductivity->set_dof_derivative_functions( { tTEMPFIDerFunc_Diff } );

    // define constitutive models
    fem::CM_Factory tCMFactory;

    std::shared_ptr< fem::Constitutive_Model > tCMLeaderDiffLinIso =
            tCMFactory.create_CM( fem::Constitutive_Type::DIFF_LIN_ISO );
    tCMLeaderDiffLinIso->set_dof_type_list( { { MSI::Dof_Type::TEMP } } );
    tCMLeaderDiffLinIso->set_property( tPropLeaderConductivity, "Conductivity" );
    tCMLeaderDiffLinIso->set_space_dim( 3 );
    tCMLeaderDiffLinIso->set_local_properties();

    std::shared_ptr< fem::Constitutive_Model > tCMFollowerDiffLinIso = tCMFactory.create_CM( fem::Constitutive_Type::DIFF_LIN_ISO );
    tCMFollowerDiffLinIso->set_dof_type_list( { { MSI::Dof_Type::TEMP } } );
    tCMFollowerDiffLinIso->set_property( tPropFollowerConductivity, "Conductivity" );
    tCMFollowerDiffLinIso->set_space_dim( 3 );
    tCMFollowerDiffLinIso->set_local_properties();

    // define stabilization parameters
    fem::SP_Factory tSPFactory;

    std::shared_ptr< fem::Stabilization_Parameter > tSPNitscheInterface =
            tSPFactory.create_SP( fem::Stabilization_Type::NITSCHE_INTERFACE );
    tSPNitscheInterface->set_parameters( { { { 1.0 } } } );
    tSPNitscheInterface->set_property( tPropLeaderConductivity, "Material", mtk::Leader_Follower::LEADER );
    tSPNitscheInterface->set_property( tPropFollowerConductivity, "Material", mtk::Leader_Follower::FOLLOWER );

    // create a dummy fem cluster and set it to SP
    fem::Cluster* tCluster = new fem::Cluster();
    tSPNitscheInterface->set_cluster( tCluster );

    // define the IWGs
    fem::IWG_Factory tIWGFactory;

    std::shared_ptr< fem::IWG > tIWG =
            tIWGFactory.create_IWG( tIWGType );
    tIWG->set_residual_dof_type( tTempDofTypes );
    tIWG->set_dof_type_list( tTempDofTypes, mtk::Leader_Follower::LEADER );
    tIWG->set_dof_type_list( tTempDofTypes, mtk::Leader_Follower::FOLLOWER );
    tIWG->set_constitutive_model( tCMLeaderDiffLinIso, "Diffusion", mtk::Leader_Follower::LEADER );
    tIWG->set_constitutive_model( tCMFollowerDiffLinIso, "Diffusion", mtk::Leader_Follower::FOLLOWER );
    tIWG->set_stabilization_parameter( tSPNitscheInterface, "NitscheInterface" );

    // init set info
    //------------------------------------------------------------------------------
    // set a fem set pointer
    MSI::Equation_Set* tSet = new fem::Set();
    static_cast< fem::Set* >( tSet )->set_set_type( fem::Element_Type::DOUBLE_SIDESET );
    tIWG->set_set_pointer( static_cast< fem::Set* >( tSet ) );

    // set size for the set EqnObjDofTypeList
    tIWG->mSet->mUniqueDofTypeList.resize( 100, MSI::Dof_Type::END_ENUM );

    // set size and populate the set dof type map
    tIWG->mSet->mUniqueDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
    tIWG->mSet->mUniqueDofTypeMap( static_cast< int >( MSI::Dof_Type::TEMP ) ) = 0;

    // set size and populate the set leader dof type map
    tIWG->mSet->mLeaderDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
    tIWG->mSet->mLeaderDofTypeMap( static_cast< int >( MSI::Dof_Type::TEMP ) ) = 0;

    // set size and populate the set follower dof type map
    tIWG->mSet->mFollowerDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
    tIWG->mSet->mFollowerDofTypeMap( static_cast< int >( MSI::Dof_Type::TEMP ) ) = 0;

    // loop on the space dimension
    for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
    {
        // set geometry inputs
        //------------------------------------------------------------------------------

        // create and set normal
        Matrix< DDRMat > tNormal( iSpaceDim, 1, 0.5 );
        tNormal = tNormal / norm( tNormal );
        tIWG->set_normal( tNormal );

        // set space dimension to CM, SP
        tCMLeaderDiffLinIso->set_space_dim( iSpaceDim );
        tCMFollowerDiffLinIso->set_space_dim( iSpaceDim );
        tSPNitscheInterface->set_space_dim( iSpaceDim );

        // switch on space dimension
        switch ( iSpaceDim )
        {
            case 2:
            {
                // set geometry type
                tGeometryType = mtk::Geometry_Type::QUAD;

                // fill space coeff xHat
                tXHat = { { 0.0, 0.0 },
                    { 1.0, 0.0 },
                    { 1.0, 1.0 },
                    { 0.0, 1.0 } };
                break;
            }
            case 3:
            {
                // set geometry type
                tGeometryType = mtk::Geometry_Type::HEX;

                // fill space coeff xHat
                tXHat = { { 0.0, 0.0, 0.0 },
                    { 1.0, 0.0, 0.0 },
                    { 1.0, 1.0, 0.0 },
                    { 0.0, 1.0, 0.0 },
                    { 0.0, 0.0, 1.0 },
                    { 1.0, 0.0, 1.0 },
                    { 1.0, 1.0, 1.0 },
                    { 0.0, 1.0, 1.0 } };
                break;
            }
            default:
            {
                MORIS_ERROR( false, " QUAD or HEX only." );
                break;
            }
        }

        // space and time geometry interpolators
        //------------------------------------------------------------------------------
        // create a space geometry interpolation rule
        mtk::Interpolation_Rule tGIRule( tGeometryType,
                mtk::Interpolation_Type::LAGRANGE,
                mtk::Interpolation_Order::LINEAR,
                mtk::Interpolation_Type::LAGRANGE,
                mtk::Interpolation_Order::LINEAR );

        // create a space time geometry interpolator
        Geometry_Interpolator tGI = Geometry_Interpolator( tGIRule );

        // create time coeff tHat
        Matrix< DDRMat > tTHat = { { 0.0 }, { 1.0 } };

        // set the coefficients xHat, tHat
        tGI.set_coeff( tXHat, tTHat );

        // loop on the interpolation order
        for ( uint iInterpOrder = 1; iInterpOrder < 4; iInterpOrder++ )
        {
            // integration points
            //------------------------------------------------------------------------------
            // get an integration order
            mtk::Integration_Order tIntegrationOrder = tIntegrationOrders( iSpaceDim - 2 );

            // create an integration rule
            mtk::Integration_Rule tIntegrationRule(
                    tGeometryType,
                    mtk::Integration_Type::GAUSS,
                    tIntegrationOrder,
                    mtk::Geometry_Type::LINE,
                    mtk::Integration_Type::GAUSS,
                    mtk::Integration_Order::BAR_1 );

            // create an integrator
            mtk::Integrator tIntegrator( tIntegrationRule );

            // get integration points
            Matrix< DDRMat > tIntegPoints;
            tIntegrator.get_points( tIntegPoints );

            // field interpolators
            //------------------------------------------------------------------------------
            // create an interpolation order
            mtk::Interpolation_Order tInterpolationOrder = tInterpolationOrders( iInterpOrder - 1 );

            // number of dof for interpolation order
            uint tNumCoeff = tNumCoeffs( iSpaceDim - 2, iInterpOrder - 1 );

            // get number of dof per type
            int tNumDofTemp = tNumCoeff;

            // create a space time interpolation rule
            mtk::Interpolation_Rule tFIRule( tGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    tInterpolationOrder,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR );

            // fill coefficients for leader FI
            Matrix< DDRMat > tLeaderDOFHatTemp;
            fill_that( tLeaderDOFHatTemp, iSpaceDim, iInterpOrder );

            // create a cell of field interpolators for IWG
            Vector< Field_Interpolator* > tLeaderFIs( tTempDofTypes.size() );

            // create the field interpolator temperature
            tLeaderFIs( 0 ) = new Field_Interpolator( 1, tFIRule, &tGI, tTempDofTypes( 0 ) );
            tLeaderFIs( 0 )->set_coeff( tLeaderDOFHatTemp );

            // fill random coefficients for follower FI
            Matrix< DDRMat > tFollowerDOFHatTemp;
            fill_that( tFollowerDOFHatTemp, iSpaceDim, iInterpOrder );

            // create a cell of field interpolators for IWG
            Vector< Field_Interpolator* > tFollowerFIs( tTempDofTypes.size() );

            // create the field interpolator temperature
            tFollowerFIs( 0 ) = new Field_Interpolator( 1, tFIRule, &tGI, tTempDofTypes( 0 ) );
            tFollowerFIs( 0 )->set_coeff( tFollowerDOFHatTemp );

            // for previous time step
            Vector< Field_Interpolator* > tLeaderPreviousFIs( tTempDofTypes.size() );
            Vector< Field_Interpolator* > tFollowerPreviousFIs( tTempDofTypes.size() );

            Matrix< DDRMat > tLeaderPreviousDOFHatTemp;
            Matrix< DDRMat > tFollowerPreviousDOFHatTemp;

            if ( tCheckPreviousJacobian )
            {
                tLeaderPreviousDOFHatTemp   = 1.1 * tLeaderDOFHatTemp;
                tFollowerPreviousDOFHatTemp = 0.9 * tFollowerDOFHatTemp;

                tLeaderPreviousFIs( 0 ) = new Field_Interpolator( 1, tFIRule, &tGI, tTempDofTypes( 0 ) );
                tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatTemp );

                tFollowerPreviousFIs( 0 ) = new Field_Interpolator( 1, tFIRule, &tGI, tTempDofTypes( 0 ) );
                tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatTemp );
            }

            // set size and fill the set residual assembly map
            tIWG->mSet->mResDofAssemblyMap.resize( 2 * tTempDofTypes.size() );
            tIWG->mSet->mResDofAssemblyMap( 0 ) = { { 0, tNumDofTemp - 1 } };
            tIWG->mSet->mResDofAssemblyMap( 1 ) = { { tNumDofTemp, 2 * tNumDofTemp - 1 } };

            // set size and fill the set jacobian assembly map
            Matrix< DDSMat > tJacAssembly = { { 0, tNumDofTemp - 1 }, { tNumDofTemp, 2 * tNumDofTemp - 1 } };
            tIWG->mSet->mJacDofAssemblyMap.resize( 2 * tTempDofTypes.size() );
            tIWG->mSet->mJacDofAssemblyMap( 0 ) = tJacAssembly;
            tIWG->mSet->mJacDofAssemblyMap( 1 ) = tJacAssembly;

            // set size and init the set residual and jacobian
            tIWG->mSet->mResidual.resize( 1 );
            tIWG->mSet->mResidual( 0 ).set_size( 2 * tNumDofTemp, 1, 0.0 );
            tIWG->mSet->mJacobian.set_size( 2 * tNumDofTemp, 2 * tNumDofTemp, 0.0 );

            // build global dof type list
            tIWG->get_global_dof_type_list();

            // populate the requested leader dof type
            tIWG->mRequestedLeaderGlobalDofTypes   = tTempDofTypes;
            tIWG->mRequestedFollowerGlobalDofTypes = tTempDofTypes;

            // create a field interpolator manager
            Vector< Vector< enum gen::PDV_Type > >   tDummyDv;
            Vector< Vector< enum mtk::Field_Type > > tDummyField;
            Field_Interpolator_Manager               tLeaderFIManager( tTempDofTypes, tDummyDv, tDummyField, tSet );
            Field_Interpolator_Manager               tFollowerFIManager( tTempDofTypes, tDummyDv, tDummyField, tSet );

            // populate the field interpolator manager
            tLeaderFIManager.mFI                       = tLeaderFIs;
            tLeaderFIManager.mIPGeometryInterpolator   = &tGI;
            tLeaderFIManager.mIGGeometryInterpolator   = &tGI;
            tFollowerFIManager.mFI                     = tFollowerFIs;
            tFollowerFIManager.mIPGeometryInterpolator = &tGI;
            tFollowerFIManager.mIGGeometryInterpolator = &tGI;

            // set the interpolator manager to the set
            tIWG->mSet->mLeaderFIManager   = &tLeaderFIManager;
            tIWG->mSet->mFollowerFIManager = &tFollowerFIManager;

            // set IWG field interpolator manager
            tIWG->set_field_interpolator_manager( &tLeaderFIManager, mtk::Leader_Follower::LEADER );
            tIWG->set_field_interpolator_manager( &tFollowerFIManager, mtk::Leader_Follower::FOLLOWER );

            Field_Interpolator_Manager tLeaderPreviousFIManager( tTempDofTypes, tDummyDv, tDummyField, tSet );
            Field_Interpolator_Manager tFollowerPreviousFIManager( tTempDofTypes, tDummyDv, tDummyField, tSet );

            if ( tCheckPreviousJacobian )
            {
                // populate the field interpolator manager
                tLeaderPreviousFIManager.mFI                       = tLeaderPreviousFIs;
                tLeaderPreviousFIManager.mIPGeometryInterpolator   = &tGI;
                tLeaderPreviousFIManager.mIGGeometryInterpolator   = &tGI;
                tFollowerPreviousFIManager.mFI                     = tFollowerPreviousFIs;
                tFollowerPreviousFIManager.mIPGeometryInterpolator = &tGI;
                tFollowerPreviousFIManager.mIGGeometryInterpolator = &tGI;

                // set the interpolator manager to the set
                tIWG->mSet->mLeaderPreviousFIManager   = &tLeaderPreviousFIManager;
                tIWG->mSet->mFollowerPreviousFIManager = &tFollowerPreviousFIManager;

                // set IWG field interpolator manager
                tIWG->set_field_interpolator_manager_previous_time( &tLeaderPreviousFIManager, mtk::Leader_Follower::LEADER );
                tIWG->set_field_interpolator_manager_previous_time( &tFollowerPreviousFIManager, mtk::Leader_Follower::FOLLOWER );
            }

            // loop over inetgration points
            uint tNumGPs = tIntegPoints.n_cols();
            for ( uint iGP = 0; iGP < tNumGPs; iGP++ )
            {
                // reset IWG evaluation flags
                tIWG->reset_eval_flags();

                // create evaluation point xi, tau
                Matrix< DDRMat > tParamPoint = tIntegPoints.get_column( iGP );

                // set integration point
                tIWG->mSet->mLeaderFIManager->set_space_time( tParamPoint );
                tIWG->mSet->mFollowerFIManager->set_space_time( tParamPoint );

                if ( tCheckPreviousJacobian )
                {
                    tIWG->mSet->mLeaderPreviousFIManager->set_space_time( tParamPoint );
                    tIWG->mSet->mFollowerPreviousFIManager->set_space_time( tParamPoint );
                }

                // check evaluation of the residual for IWG
                //------------------------------------------------------------------------------
                // reset residual
                tIWG->mSet->mResidual( 0 ).fill( 0.0 );

                // compute residual
                tIWG->compute_residual( 1.0 );

                // check evaluation of the jacobian by FD
                //------------------------------------------------------------------------------
                // reset jacobian
                tIWG->mSet->mJacobian.fill( 0.0 );

                // compute jacobian wrt previous time step
                Matrix< DDRMat > tJacobianPrevious;
                if ( tCheckPreviousJacobian )
                {
                    tIWG->compute_jacobian_previous( 1.0 );

                    // save analytic jacobian
                    tJacobianPrevious = tIWG->mSet->mJacobian;
                }

                tIWG->mSet->mJacobian.fill( 0.0 );

                // init the jacobian for IWG and FD evaluation
                Matrix< DDRMat > tJacobian;
                Matrix< DDRMat > tJacobianFD;

                // check jacobian by FD
                bool tCheckJacobian = tIWG->check_jacobian(
                        tPerturbation,
                        tEpsilon,
                        1.0,
                        tJacobian,
                        tJacobianFD,
                        true );

                // check that jacobian is symmetric for symmetric version
                if ( tIWGType == fem::IWG_Type::SPATIALDIFF_INTERFACE_SYMMETRIC_NITSCHE )
                {
                    // Relative Frobenius symmetry check without division, so an
                    // exactly zero operator also passes. Reject nonfinite norms first.
                    const real tRelativeTolerance = 1e-12;
                    const real tMatrixScale       = frobenius_norm( tJacobian );
                    const real tSymmetryError     = frobenius_norm( Matrix< DDRMat >( tJacobian - trans( tJacobian ) ) );

                    REQUIRE( std::isfinite( tMatrixScale ) );
                    REQUIRE( std::isfinite( tSymmetryError ) );
                    REQUIRE( tSymmetryError <= tRelativeTolerance * tMatrixScale );
                }

                // print for debug
                if ( !tCheckJacobian )
                {
                    std::cout << "Case: Geometry " << iSpaceDim << " Order " << iInterpOrder << " iGP " << iGP << '\n';
                }

                // require check is true
                REQUIRE( tCheckJacobian );

                // Check jacobian wrt previous time step by FD
                if ( tCheckPreviousJacobian )
                {
                    uint tCounter = 0;
                    for ( uint idir = 0; idir < tLeaderPreviousDOFHatTemp.n_cols(); idir++ )
                    {
                        for ( uint in = 0; in < tLeaderPreviousDOFHatTemp.n_rows(); in++ )
                        {
                            tLeaderPreviousDOFHatTemp( in, idir ) += tPerturbation;
                            tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatTemp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) = 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tLeaderPreviousDOFHatTemp( in, idir ) -= 2.0 * tPerturbation;
                            tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatTemp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) -= 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tLeaderPreviousDOFHatTemp( in, idir ) += tPerturbation;
                            tCounter++;
                        }
                    }
                    // reset the leader dof hat displacement
                    tLeaderPreviousFIs( 0 )->set_coeff( tLeaderPreviousDOFHatTemp );

                    // FD wrt displacements on follower side
                    for ( uint idir = 0; idir < tFollowerPreviousDOFHatTemp.n_cols(); idir++ )
                    {
                        for ( uint in = 0; in < tFollowerPreviousDOFHatTemp.n_rows(); in++ )
                        {
                            tFollowerPreviousDOFHatTemp( in, idir ) += tPerturbation;
                            tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatTemp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) = 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tFollowerPreviousDOFHatTemp( in, idir ) -= 2.0 * tPerturbation;
                            tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatTemp );

                            tIWG->reset_eval_flags();
                            tIWG->mSet->mResidual( 0 ).fill( 0.0 );
                            tIWG->compute_residual( 1.0 );

                            tJacobianFD.get_column( tCounter ) -= 0.5 / tPerturbation * tIWG->mSet->mResidual( 0 );

                            tFollowerPreviousDOFHatTemp( in, idir ) += tPerturbation;
                            tCounter++;
                        }
                    }

                    // reset the follower dof hat displacement
                    tFollowerPreviousFIs( 0 )->set_coeff( tFollowerPreviousDOFHatTemp );

                    tIWG->reset_eval_flags();

                    real errorNorm = norm( tJacobianPrevious - tJacobianFD ) / ( norm( tJacobianFD ) + MORIS_REAL_EPS );

                    real tAbsoluteErrorNorm = norm( tJacobianPrevious - tJacobianFD );

                    bool tPassedCheck = true;
                    if ( errorNorm > tEpsilon && tAbsoluteErrorNorm > 0.1 * tEpsilon )
                    {
                        tPassedCheck = false;
                        fprintf( stdout, "Jacobian wrt previous time relative error norm = %e\n", errorNorm );
                        print( tJacobianPrevious, "AnalyticalJacobian" );
                        print( tJacobianFD, "FDJacobian" );
                        print( tJacobianPrevious - tJacobianFD, "Jacobian error" );
                    }

                    // check if the test passed
                    REQUIRE( tPassedCheck );
                }
            }

            // clean up
            tLeaderFIs.clear();
            tFollowerFIs.clear();
            tLeaderPreviousFIs.clear();
            tFollowerPreviousFIs.clear();
        }
    }
}

TEST_CASE( "IWG_Diff_Interface_Symmetric", "[moris],[fem],[IWG_Diff_Interface_Symmetric]" )
{
    UT_IWG_Diff_Interface_Core( fem::IWG_Type::SPATIALDIFF_INTERFACE_SYMMETRIC_NITSCHE );
}

TEST_CASE( "IWG_Diff_Interface_Unsymmetric", "[moris],[fem],[IWG_Diff_Interface_Unsymmetric]" )
{
    UT_IWG_Diff_Interface_Core( fem::IWG_Type::SPATIALDIFF_INTERFACE_UNSYMMETRIC_NITSCHE );
}
