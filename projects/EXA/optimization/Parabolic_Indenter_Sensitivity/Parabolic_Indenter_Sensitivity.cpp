/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Parabolic_Indenter_Sensitivity.cpp
 *
 */

#include "cl_Bitset.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "GEN_Data_Types.hpp"
#include "cl_Matrix.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "parameters.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"

#include <algorithm>
#include <string>

//---------------------------------------------------------------

#define F2STR( func ) #func

using moris::fem::IWG_Type;

//---------------------------------------------------------------

// The EXA driver sets the contact configuration before loading this library.
// Standalone inputs use frictionless Mlika contact by default.
#ifdef MORIS_INDENTER_TEST_DRIVER
extern bool        gIndenterUseSeitz;
extern moris::real gIndenterFrictionCoefficient;
#else
bool        gIndenterUseSeitz            = false;
moris::real gIndenterFrictionCoefficient = -1.0;
#endif

// Library from which the optimization module loads the user-defined problem.
#ifndef MORIS_EXAMPLE_INPUT_LIBRARY
#define MORIS_EXAMPLE_INPUT_LIBRARY "./Parabolic_Indenter_Sensitivity.so"
#endif

//---------------------------------------------------------------

#ifdef __cplusplus
extern "C" {
#endif
namespace moris
{
    /* ------------------------------------------- Domain ------------------------------------------- */

    // unit square centered at the origin
    real tWidth  = 1.0;
    real tHeight = 1.0;

    uint tNumElemsX = 10;
    uint tNumElemsY = 10;

    std::string tInterpolationOrder = "2";

    /* ------------------------------------------ Geometry ------------------------------------------ */

    // The gap is centered on a mesh line, so that no element is cut by both
    // contact surfaces. Shape derivatives are not available for such elements.
    real tInitialGap = 0.01;
    real tGapCenterY = 0.0;

    // Top body: y > apex + curvature * ( x - center )^2. The curvature keeps
    // the indenter away from the side walls, so that it can move sideways.
    real tTopCenterX   = 0.0;
    real tTopApexY     = tGapCenterY + tInitialGap / 2.0;
    real tTopCurvature = 2.2;

    // Bottom body: block with a flat contact surface
    real tBottomSurfaceY = tGapCenterY - tInitialGap / 2.0;

    /* ------------------------------------------ Materials ----------------------------------------- */

    real tTopEmod    = 1000.0;
    real tBottomEmod = 1000.0;
    real tTopPois    = 0.3;
    real tBottomPois = 0.3;

    /* ------------------------------------------- Loading ------------------------------------------ */

    // The outer boundaries of both bodies move towards each other by the same
    // amount. The top boundary also moves sideways to create tangential slip.
    real tPenetration            = 0.025;
    real tVerticalDisplacement   = ( tInitialGap + tPenetration ) / 2.0;
    real tHorizontalDisplacement = 0.02;

    // The displacements are ramped linearly over physical load steps of unit
    // length, so that converged previous steps enter the slip increments.
    sint tNumLoadSteps = 3;

    /* ------------------------------------------- Contact ------------------------------------------ */

    // Full Newton steps can fail because contact points switch on and off between
    // iterations. In mesh studies from 10x10 to 40x40 elements, Mlika's formulation
    // converged on all meshes with 10, but not with 20; Seitz's formulation converged
    // on all meshes with 20, but not with 10.
    real tContactStabilization = gIndenterUseSeitz ? 20.0 : 10.0;

    // friction coefficient (nonpositive: frictionless) / tangential penalty
    // (nonpositive: use normal penalty) / penalty-only flag / debug flag
    std::string tContactParameters = std::to_string( gIndenterFrictionCoefficient ) + "/-1.0/0.0/0.0";

    // ray tracing used to pair the contact surfaces
    real tMaxNegativeRayLength = -0.08;
    real tMaxPositiveRayLength = 0.5;

    mtk::Integration_Order tNonconformalIntegrationOrder = mtk::Integration_Order::BAR_2;

    /* ------------------------------------------- Solver ------------------------------------------- */

    sint tMaxIterations  = 200;
    real tRelResNormDrop = 1e-10;
    real tRelaxation     = 1.0;

    /* ---------------------------------------- Sensitivities --------------------------------------- */

    // Perturbation of quadrature-point quantities in the semi-analytical adjoint
    real tFEMPerturbationSize = 1e-6;

    // Perturbations of the design variables in the sweep; one row per variable
    // in the order: top center x, top apex y, top curvature, bottom surface y,
    // top Young's modulus
    std::string tSweepPerturbationSizes = "1e-6;1e-6;1e-5;1e-6;1e-2";

    // strain energy bottom, volume top, volume bottom, final displacement top
    uint tNumConstraints = 4;

    /* ----------------------------------------- Mesh Sets ------------------------------------------ */

    std::string tDomainTop    = "HMR_dummy_n_p1,HMR_dummy_c_p1";
    std::string tDomainBottom = "HMR_dummy_n_p2,HMR_dummy_c_p2";
    std::string tDomain       = tDomainTop + "," + tDomainBottom;

    std::string tContactInterfaceTop    = "ncss|iside_b0_1_b1_0|iside_b0_2_b1_0";
    std::string tContactInterfaceBottom = "ncss|iside_b0_2_b1_0|iside_b0_1_b1_0";
    std::string tContactInterface       = tContactInterfaceBottom + "," + tContactInterfaceTop;

    /* ------------------------------------------ File I/O ------------------------------------------ */

    std::string tOutputFileName = "Parabolic_Indenter_Sensitivity.exo";
    std::string tHdf5FileName   = "Parabolic_Indenter_Sensitivity.hdf5";

    /* ---------------------------------------------------------------------------------------------- */
    /*                                       Geometry Functions                                       */
    /* ---------------------------------------------------------------------------------------------- */

    // The level sets are positive inside the bodies; the remaining phase is void.
    uint Phase_Index_Split( const Bitset< 2 > &aGeometrySigns )
    {
        // top body
        if ( aGeometrySigns.test( 0 ) )
        {
            return 1;
        }

        // bottom body
        if ( aGeometrySigns.test( 1 ) )
        {
            return 2;
        }

        // void
        return 0;
    }

    //------------------------------------------------------------------------------

    // Level set of the parabolic indenter; parameters: center x, apex y, curvature
    real Parabola(
            const Matrix< DDRMat > &aCoordinates,
            const Vector< real >   &aGeometryParameters )
    {
        real tX = aCoordinates( 0 ) - aGeometryParameters( 0 );
        real tY = aCoordinates( 1 ) - aGeometryParameters( 1 );

        return tY - aGeometryParameters( 2 ) * tX * tX;
    }

    //------------------------------------------------------------------------------

    // Derivatives of the parabola level set with respect to its parameters
    void Parabola_Derivative(
            const Matrix< DDRMat > &aCoordinates,
            const Vector< real >   &aGeometryParameters,
            Matrix< DDRMat >       &aFieldSensitivity )
    {
        real tX = aCoordinates( 0 ) - aGeometryParameters( 0 );

        aFieldSensitivity.set_size( 1, 3 );

        aFieldSensitivity( 0 ) = 2.0 * aGeometryParameters( 2 ) * tX;
        aFieldSensitivity( 1 ) = -1.0;
        aFieldSensitivity( 2 ) = -tX * tX;
    }

    //------------------------------------------------------------------------------

    // Level set of the flat bottom block; parameter: surface height
    real Plane(
            const Matrix< DDRMat > &aCoordinates,
            const Vector< real >   &aGeometryParameters )
    {
        return aGeometryParameters( 0 ) - aCoordinates( 1 );
    }

    //------------------------------------------------------------------------------

    // Derivative of the plane level set with respect to the surface height
    void Plane_Derivative(
            const Matrix< DDRMat > &,
            const Vector< real > &,
            Matrix< DDRMat > &aFieldSensitivity )
    {
        aFieldSensitivity = { { 1.0 } };
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                       Property Functions                                       */
    /* ---------------------------------------------------------------------------------------------- */

    void Func_Const(
            Matrix< DDRMat >           &aPropMatrix,
            Vector< Matrix< DDRMat > > &aParameters,
            fem::Field_Interpolator_Manager * )
    {
        aPropMatrix = aParameters( 0 );
    }

    //------------------------------------------------------------------------------

    // Prescribed displacement at the end of the current load step. The evaluation
    // time is the midpoint of the time slab, hence the shift by half a step.
    void Func_Dirichlet(
            Matrix< DDRMat >                &aPropMatrix,
            Vector< Matrix< DDRMat > >      &aParameters,
            fem::Field_Interpolator_Manager *aFIManager )
    {
        real tTime = aFIManager->get_IP_geometry_interpolator()->valt()( 0 ) + 0.5;

        real tLoadFactor = std::min( 1.0, tTime / tNumLoadSteps );

        aPropMatrix = aParameters( 0 ) * tLoadFactor;
    }

    //------------------------------------------------------------------------------

    // Constrain only the x-displacement on symmetry planes.
    void Func_Select_X(
            Matrix< DDRMat > &aPropMatrix,
            Vector< Matrix< DDRMat > > &,
            fem::Field_Interpolator_Manager * )
    {
        aPropMatrix.set_size( 2, 2, 0.0 );
        aPropMatrix( 0, 0 ) = 1.0;
    }

    //------------------------------------------------------------------------------

    // Young's modulus of the top body, controlled by a design variable
    void Func_Youngs_Design(
            Matrix< DDRMat > &aPropMatrix,
            Vector< Matrix< DDRMat > > &,
            fem::Field_Interpolator_Manager *aFIManager )
    {
        aPropMatrix = aFIManager->get_field_interpolators_for_type( gen::PDV_Type::ELASTIC_MODULUS )->val();
    }

    //------------------------------------------------------------------------------

    void Func_Youngs_Design_Derivative(
            Matrix< DDRMat > &aPropMatrix,
            Vector< Matrix< DDRMat > > &,
            fem::Field_Interpolator_Manager *aFIManager )
    {
        aPropMatrix = aFIManager->get_field_interpolators_for_type( gen::PDV_Type::ELASTIC_MODULUS )->N();
    }

    //------------------------------------------------------------------------------

    // Write output for every load step.
    bool Output_Criterion( tsa::Time_Solver * )
    {
        return true;
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                     Optimization Functions                                     */
    /* ---------------------------------------------------------------------------------------------- */

    // The first criterion is the objective; the others are the constraints.

    Matrix< DDSMat > get_constraint_types()
    {
        return Matrix< DDSMat >( tNumConstraints, 1, 1 );
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > compute_objectives(
            const Vector< real > &,
            const Vector< real > &aCriteria )
    {
        return { { aCriteria( 0 ) } };
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > compute_dobjective_dadv(
            const Vector< real > &aADVs,
            const Vector< real > & )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > compute_dobjective_dcriteria(
            const Vector< real > &,
            const Vector< real > &aCriteria )
    {
        Matrix< DDRMat > tDObjectiveDCriteria( 1, aCriteria.size(), 0.0 );

        tDObjectiveDCriteria( 0 ) = 1.0;

        return tDObjectiveDCriteria;
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > compute_constraints(
            const Vector< real > &,
            const Vector< real > &aCriteria )
    {
        Matrix< DDRMat > tConstraints( tNumConstraints, 1 );

        for ( uint iConstraint = 0; iConstraint < tNumConstraints; iConstraint++ )
        {
            tConstraints( iConstraint ) = aCriteria( iConstraint + 1 );
        }

        return tConstraints;
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > compute_dconstraint_dadv(
            const Vector< real > &aADVs,
            const Vector< real > & )
    {
        return Matrix< DDRMat >( tNumConstraints, aADVs.size(), 0.0 );
    }

    //------------------------------------------------------------------------------

    Matrix< DDRMat > compute_dconstraint_dcriteria(
            const Vector< real > &,
            const Vector< real > &aCriteria )
    {
        Matrix< DDRMat > tDConstraintDCriteria( tNumConstraints, aCriteria.size(), 0.0 );

        for ( uint iConstraint = 0; iConstraint < tNumConstraints; iConstraint++ )
        {
            tDConstraintDCriteria( iConstraint, iConstraint + 1 ) = 1.0;
        }

        return tDConstraintDCriteria;
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### OPT ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void OPTParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", true );
        aParameterLists.set( "problem", "user_defined" );
        aParameterLists.set( "library", MORIS_EXAMPLE_INPUT_LIBRARY );

        // Evaluate the adjoint sensitivities and full-workflow finite differences
        // at the nominal design.
        aParameterLists( OPT::ALGORITHMS ).add_parameter_list( opt::Optimization_Algorithm_Type::SWEEP );
        aParameterLists.set( "hdf5_path", tHdf5FileName );
        aParameterLists.set( "num_evaluations_per_adv", "1" );
        aParameterLists.set( "include_bounds", false );
        aParameterLists.set( "finite_difference_type", "all" );
        aParameterLists.set( "finite_difference_epsilons", tSweepPerturbationSizes );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### HMR ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void HMRParameterList( Module_Parameter_Lists &aParameterLists )
    {
        // domain
        aParameterLists.set( "number_of_elements_per_dimension", tNumElemsX, tNumElemsY );
        aParameterLists.set( "domain_dimensions", tWidth, tHeight );
        aParameterLists.set( "domain_offset", -0.5 * tWidth, -0.5 * tHeight );

        // Lagrange mesh
        aParameterLists.set( "lagrange_pattern", "0" );
        aParameterLists.set( "lagrange_orders", tInterpolationOrder );
        aParameterLists.set( "lagrange_output_meshes", "0" );

        // B-spline mesh
        aParameterLists.set( "bspline_pattern", "0" );
        aParameterLists.set( "bspline_orders", tInterpolationOrder );
        aParameterLists.set( "lagrange_to_bspline", "0" );
        aParameterLists.set( "truncate_bsplines", true );

        // refinement
        aParameterLists.set( "refinement_buffer", 1 );
        aParameterLists.set( "staircase_buffer", 0 );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### XTK ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void XTKParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "enrich_mesh_indices", "0" );
        aParameterLists.set( "ghost_stab", true );
        aParameterLists.set( "multigrid", false );
        aParameterLists.set( "verbose", false );
        aParameterLists.set( "print_enriched_ig_mesh", false );
        aParameterLists.set( "exodus_output_XTK_ig_mesh", false );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### GEN ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void GENParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "number_of_phases", 3 );
        aParameterLists.set( "phase_function_name", F2STR( Phase_Index_Split ) );

        // design criteria: objective followed by the constraints
        aParameterLists.set( "IQI_types",
                "IQIStrainEnergyTop",
                "IQIStrainEnergyBottom",
                "IQIVolumeTop",
                "IQIVolumeBottom",
                "IQITopXIntegral" );

        // material design variable type
        aParameterLists.set( "PDV_types", "ELASTIC_MODULUS" );

        /* --------------------------------------- Top Geometry --------------------------------------- */
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
        aParameterLists.set( "field_function_name", F2STR( Parabola ) );
        aParameterLists.set( "sensitivity_function_name", F2STR( Parabola_Derivative ) );
        aParameterLists.set( "number_of_refinements", 0 );
        aParameterLists.set( "refinement_mesh_index", 0 );
        aParameterLists.set( "use_multilinear_interpolation", true );

        // Equal bounds make the sweep evaluate the nominal design.
        aParameterLists.insert( "variable_1", Design_Variable( tTopCenterX, tTopCenterX, tTopCenterX ) );
        aParameterLists.insert( "variable_2", Design_Variable( tTopApexY, tTopApexY, tTopApexY ) );
        aParameterLists.insert( "variable_3", Design_Variable( tTopCurvature, tTopCurvature, tTopCurvature ) );

        /* -------------------------------------- Bottom Geometry ------------------------------------- */
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
        aParameterLists.set( "field_function_name", F2STR( Plane ) );
        aParameterLists.set( "sensitivity_function_name", F2STR( Plane_Derivative ) );
        aParameterLists.set( "number_of_refinements", 0 );
        aParameterLists.set( "refinement_mesh_index", 0 );
        aParameterLists.set( "use_multilinear_interpolation", true );
        aParameterLists.insert( "variable_1", Design_Variable( tBottomSurfaceY, tBottomSurfaceY, tBottomSurfaceY ) );

        /* ------------------------------------ Top Young's Modulus ----------------------------------- */
        aParameterLists( GEN::PROPERTIES ).add_parameter_list( gen::Field_Type::CONSTANT );
        aParameterLists.set( "name", "TopYoungsModulus" );
        aParameterLists.set( "constant", tTopEmod, tTopEmod, tTopEmod );
        aParameterLists.set( "pdv_type", "ELASTIC_MODULUS" );
        aParameterLists.set( "pdv_mesh_set_names", "HMR_dummy_n_p1", "HMR_dummy_c_p1" );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### FEM ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void FEMParameterList( Module_Parameter_Lists &aParameterLists )
    {
        // Both bodies use the same formulation; loop over them where possible.
        Vector< std::string > tSides = { "Top", "Bottom" };

        /* -------------------------------------------------------------------------------------------- */
        /*                                            Phases                                            */
        /* -------------------------------------------------------------------------------------------- */

        Parameter_List pl = prm::create_phase_parameter_list();
        pl.set( "phase_name", "PhaseVoid" );
        pl.set( "phase_indices", "0" );
        aParameterLists( FEM::PHASES ).add_parameter_list( pl );

        pl = prm::create_phase_parameter_list();
        pl.set( "phase_name", "PhaseTop" );
        pl.set( "phase_indices", "1" );
        aParameterLists( FEM::PHASES ).add_parameter_list( pl );

        pl = prm::create_phase_parameter_list();
        pl.set( "phase_name", "PhaseBottom" );
        pl.set( "phase_indices", "2" );
        aParameterLists( FEM::PHASES ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                           Properties                                         */
        /* -------------------------------------------------------------------------------------------- */

        /* -------------------------------------- Young's Modulus ------------------------------------- */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropYoungsTop" );
        pl.set( "function_parameters", "1.0" );
        pl.set( "value_function", F2STR( Func_Youngs_Design ) );
        pl.set( "dv_dependencies", "ELASTIC_MODULUS" );
        pl.set( "dv_derivative_functions", F2STR( Func_Youngs_Design_Derivative ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropYoungsBottom" );
        pl.set( "function_parameters", std::to_string( tBottomEmod ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* --------------------------------------- Poisson's Ratio ------------------------------------ */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropPoissonTop" );
        pl.set( "function_parameters", std::to_string( tTopPois ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropPoissonBottom" );
        pl.set( "function_parameters", std::to_string( tBottomPois ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* ---------------------------------- Prescribed Displacements -------------------------------- */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropDirichletTop" );
        pl.set( "function_parameters", std::to_string( tHorizontalDisplacement ) + ";" + std::to_string( -tVerticalDisplacement ) );
        pl.set( "value_function", F2STR( Func_Dirichlet ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropDirichletBottom" );
        pl.set( "function_parameters", "0.0;" + std::to_string( tVerticalDisplacement ) );
        pl.set( "value_function", F2STR( Func_Dirichlet ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* -------------------------------------- Symmetry Plane -------------------------------------- */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropFixed" );
        pl.set( "function_parameters", "0.0;0.0" );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropSelectX" );
        pl.set( "function_parameters", "0.0;0.0" );
        pl.set( "value_function", F2STR( Func_Select_X ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                      Constitutive Models                                     */
        /* -------------------------------------------------------------------------------------------- */

        // compressible Neo-Hookean material in plane strain
        for ( auto const &tSide : tSides )
        {
            pl = prm::create_constitutive_model_parameter_list();
            pl.set( "constitutive_name", "Material" + tSide );
            pl.set( "phase_name", "Phase" + tSide );
            pl.set( "constitutive_type", (uint)fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS );
            pl.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
            pl.set( "properties", "PropYoungs" + tSide + ",YoungsModulus;PropPoisson" + tSide + ",PoissonRatio" );
            pl.set( "model_type", fem::Model_Type::PLANE_STRAIN );
            aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                    Stabilization Parameters                                  */
        /* -------------------------------------------------------------------------------------------- */

        for ( auto const &tSide : tSides )
        {
            // Nitsche penalty for prescribed displacements and symmetry planes
            pl = prm::create_stabilization_parameter_parameter_list();
            pl.set( "stabilization_name", "SPDirichletNitsche" + tSide );
            pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
            pl.set( "function_parameters", "100.0" );
            pl.set( "leader_phase_name", "Phase" + tSide );
            pl.set( "leader_properties", "PropYoungs" + tSide + ",Material" );
            aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

            // Nitsche penalty for contact
            pl = prm::create_stabilization_parameter_parameter_list();
            pl.set( "stabilization_name", "SPContactInterface" + tSide );
            pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
            pl.set( "function_parameters", std::to_string( tContactStabilization ) + ";1.0" );
            pl.set( "leader_phase_name", "Phase" + tSide );
            pl.set( "leader_properties", "PropYoungs" + tSide + ",Material" );
            aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

            // ghost penalty for cut cells
            pl = prm::create_stabilization_parameter_parameter_list();
            pl.set( "stabilization_name", "SPGPDispl" + tSide );
            pl.set( "stabilization_type", (uint)fem::Stabilization_Type::GHOST_DISPL );
            pl.set( "function_parameters", "0.05" );
            pl.set( "leader_phase_name", "Phase" + tSide );
            pl.set( "follower_phase_name", "Phase" + tSide );
            pl.set( "leader_properties", "PropYoungs" + tSide + ",Material" );
            aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                             IWGs                                             */
        /* -------------------------------------------------------------------------------------------- */

        for ( auto const &tSide : tSides )
        {
            // bulk
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGBulkStruct" + tSide );
            pl.set( "IWG_type", (uint)IWG_Type::STRUC_NON_LINEAR_BULK_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::BULK );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tSide );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_constitutive_models", "Material" + tSide + ",ElastLinIso" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );

            // prescribed displacement on the upper or lower domain boundary
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGDirichlet" + tSide );
            pl.set( "IWG_type", (uint)IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tSide );
            pl.set( "side_ordinals", tSide == "Top" ? "3" : "1" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_properties", "PropDirichlet" + tSide + ",Dirichlet" );
            pl.set( "leader_constitutive_models", "Material" + tSide + ",ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitsche" + tSide + ",DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );

            // ghost stabilization
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGGPDispl" + tSide );
            pl.set( "IWG_type", (uint)IWG_Type::GHOST_NORMAL_FIELD );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::DOUBLE_SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tSide );
            pl.set( "follower_phase_name", "Phase" + tSide );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "follower_dof_dependencies", "UX,UY" );
            pl.set( "stabilization_parameters", "SPGPDispl" + tSide + ",GhostSP" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* ---------------------------------------- Symmetry ------------------------------------------ */

        // Only the bottom body touches the side walls ( 4: west, 2: east ).
        pl = prm::create_IWG_parameter_list();
        pl.set( "IWG_name", "IWGSymmetryBottom" );
        pl.set( "IWG_type", (uint)IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
        pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
        pl.set( "dof_residual", "UX,UY" );
        pl.set( "leader_phase_name", "PhaseBottom" );
        pl.set( "side_ordinals", "2,4" );
        pl.set( "leader_dof_dependencies", "UX,UY" );
        pl.set( "leader_properties", "PropFixed,Dirichlet;PropSelectX,Select" );
        pl.set( "leader_constitutive_models", "MaterialBottom,ElastLinIso" );
        pl.set( "stabilization_parameters", "SPDirichletNitscheBottom,DirichletNitsche" );
        aParameterLists( FEM::IWG ).add_parameter_list( pl );

        /* ------------------------------------- Contact Interface ------------------------------------ */

        IWG_Type tContactIWGType = gIndenterUseSeitz
                                         ? IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC
                                         : IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_UNSYMMETRIC;

        // Unbiased contact: each surface is the leader once.
        for ( auto const &tLeader : tSides )
        {
            std::string tFollower = tLeader == "Top" ? "Bottom" : "Top";

            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGContactInterface" + tLeader );
            pl.set( "IWG_type", (uint)tContactIWGType );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::NONCONFORMAL_SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tLeader );
            pl.set( "neighbor_phases", "PhaseVoid" );
            pl.set( "follower_phase_name", "Phase" + tFollower );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "follower_dof_dependencies", "UX,UY" );
            pl.set( "leader_constitutive_models", "Material" + tLeader + ",ElastLinIso" );
            pl.set( "follower_constitutive_models", "Material" + tFollower + ",ElastLinIso" );
            pl.set( "stabilization_parameters", "SPContactInterface" + tLeader + ",NitscheInterface" );
            pl.set( "function_parameters", tContactParameters );
            pl.set( "analytical_jacobian", true );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                             IQIs                                             */
        /* -------------------------------------------------------------------------------------------- */

        Vector< std::string > tAxes = { "X", "Y" };

        for ( auto const &tSide : tSides )
        {
            // displacement and stress components
            for ( uint iAxis = 0; iAxis < tAxes.size(); iAxis++ )
            {
                pl = prm::create_IQI_parameter_list();
                pl.set( "IQI_name", "IQIDisp" + tSide + tAxes( iAxis ) );
                pl.set( "IQI_type", (uint)fem::IQI_Type::DOF );
                pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
                pl.set( "dof_quantity", "UX,UY" );
                pl.set( "leader_dof_dependencies", "UX,UY" );
                pl.set( "leader_phase_name", "Phase" + tSide );
                pl.set( "vectorial_field_index", static_cast< sint >( iAxis ) );
                aParameterLists( FEM::IQI ).add_parameter_list( pl );

                pl = prm::create_IQI_parameter_list();
                pl.set( "IQI_name", "IQIStress" + tSide + tAxes( iAxis ) );
                pl.set( "IQI_type", (uint)fem::IQI_Type::NORMAL_STRESS_CAUCHY );
                pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
                pl.set( "leader_dof_dependencies", "UX,UY" );
                pl.set( "leader_constitutive_models", "Material" + tSide + ",ElastLinIso" );
                pl.set( "leader_phase_name", "Phase" + tSide );
                pl.set( "vectorial_field_index", static_cast< sint >( iAxis ) );
                aParameterLists( FEM::IQI ).add_parameter_list( pl );
            }

            // strain energy
            pl = prm::create_IQI_parameter_list();
            pl.set( "IQI_name", "IQIStrainEnergy" + tSide );
            pl.set( "IQI_type", (uint)fem::IQI_Type::STRAIN_ENERGY_NL );
            pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_constitutive_models", "Material" + tSide + ",Elast" );
            pl.set( "leader_phase_name", "Phase" + tSide );
            aParameterLists( FEM::IQI ).add_parameter_list( pl );

            // volume
            pl = prm::create_IQI_parameter_list();
            pl.set( "IQI_name", "IQIVolume" + tSide );
            pl.set( "IQI_type", (uint)fem::IQI_Type::VOLUME );
            pl.set( "leader_phase_name", "Phase" + tSide );
            aParameterLists( FEM::IQI ).add_parameter_list( pl );
        }

        // integral of the x-displacement of the top body in the final load step
        pl = prm::create_IQI_parameter_list();
        pl.set( "IQI_name", "IQITopXIntegral" );
        pl.set( "IQI_type", (uint)fem::IQI_Type::DOF );
        pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
        pl.set( "dof_quantity", "UX,UY" );
        pl.set( "leader_dof_dependencies", "UX,UY" );
        pl.set( "leader_phase_name", "PhaseTop" );
        pl.set( "vectorial_field_index", 0 );
        pl.set( "time_final", static_cast< real >( tNumLoadSteps ) );
        aParameterLists( FEM::IQI ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                          Computation                                         */
        /* -------------------------------------------------------------------------------------------- */

        aParameterLists( FEM::COMPUTATION ).set( "is_analytical_forward", true );

        // State tangents are analytical; partial derivatives with respect to the
        // design are computed by central differences at the quadrature points.
        aParameterLists.set( "is_analytical_sensitivity", false );
        aParameterLists.set( "finite_difference_scheme", fem::FDScheme_Type::POINT_3_CENTRAL );
        aParameterLists.set( "finite_difference_perturbation_strategy", (uint)fem::Perturbation_Type::ABSOLUTE );
        aParameterLists.set( "finite_difference_perturbation_size", tFEMPerturbationSize );

        // contact integration and ray tracing
        aParameterLists.set( "nonconformal_integration_order", static_cast< uint >( tNonconformalIntegrationOrder ) );
        aParameterLists.set( "nonconformal_max_negative_ray_length", tMaxNegativeRayLength );
        aParameterLists.set( "nonconformal_max_positive_ray_length", tMaxPositiveRayLength );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### SOL ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void SOLParameterList( Module_Parameter_Lists &aParameterLists )
    {
        /* --------------------------------------- Linear Solver -------------------------------------- */
        Parameter_List pl = prm::create_linear_algorithm_parameter_list( sol::SolverType::AMESOS_IMPL );
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( pl );

        pl = prm::create_linear_solver_parameter_list();
        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list( pl );

        /* ------------------------------------- Nonlinear Solver ------------------------------------- */

        // Newton solver of the forward analysis; remap contact in each iteration
        pl = prm::create_nonlinear_algorithm_parameter_list();
        pl.set( "NLA_combined_res_jac_assembly", true );
        pl.set( "NLA_Linear_solver", 0 );
        pl.set( "NLA_max_iter", tMaxIterations );
        pl.set( "NLA_rel_res_norm_drop", tRelResNormDrop );
        pl.set( "NLA_relaxation_parameter", tRelaxation );
        pl.set( "NLA_remap_strategy", (uint)sol::SolverRaytracingStrategy::EveryNthIteration );
        pl.set( "NLA_remap_load_step_frequency", 1 );
        pl.set( "NLA_remap_iteration_frequency", 1 );
        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list( pl );

        // The adjoint problem is linear; further iterations only refine roundoff.
        pl = prm::create_nonlinear_algorithm_parameter_list();
        pl.set( "NLA_combined_res_jac_assembly", true );
        pl.set( "NLA_Linear_solver", 0 );
        pl.set( "NLA_max_iter", 3 );
        pl.set( "NLA_rel_res_norm_drop", tRelResNormDrop );
        pl.set( "NLA_relaxation_parameter", 1.0 );
        pl.set( "NLA_remap_strategy", (uint)sol::SolverRaytracingStrategy::EveryNthIteration );
        pl.set( "NLA_remap_load_step_frequency", 1 );
        pl.set( "NLA_remap_iteration_frequency", 1 );
        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list( pl );

        // forward solver
        pl = prm::create_nonlinear_solver_parameter_list();
        pl.set( "NLA_DofTypes", "UX,UY" );
        pl.set( "NLA_Nonlinear_solver_algorithms", "0" );
        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list( pl );

        // adjoint solver
        pl = prm::create_nonlinear_solver_parameter_list();
        pl.set( "NLA_DofTypes", "UX,UY" );
        pl.set( "NLA_Nonlinear_solver_algorithms", "1" );
        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list( pl );

        /* ---------------------------------------- Time Solver --------------------------------------- */

        // one time step of unit length per load step
        pl = prm::create_time_solver_algorithm_parameter_list();
        pl.set( "TSA_Num_Time_Steps", tNumLoadSteps );
        pl.set( "TSA_Time_Frame", static_cast< real >( tNumLoadSteps ) );
        pl.set( "TSA_Nonlinear_Solver", 0 );
        pl.set( "TSA_Nonlinear_Sensitivity_Solver", 1 );
        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list( pl );

        pl = prm::create_time_solver_parameter_list();
        pl.set( "TSA_DofTypes", "UX,UY" );
        pl.set( "TSA_Output_Indices", "0" );
        pl.set( "TSA_Output_Criteria", F2STR( Output_Criterion ) );
        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list( pl );

        /* --------------------------------------- Preconditioner ------------------------------------- */
        pl = prm::create_preconditioner_parameter_list( sol::PreconditionerType::NONE );
        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( pl );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### MSI ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void MSIParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "UX", 0 );
        aParameterLists.set( "UY", 0 );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### VIS ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void VISParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", tOutputFileName ) );
        aParameterLists.set( "Mesh_Type", (uint)vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", tDomain + "," + tContactInterface );

        // Nodal displacements, average element stresses and global quantities.
        // The result checks rely on this order.
        aParameterLists.set( "Field_Names",
                "UTopX,UTopY,UBottomX,UBottomY,"
                "StressTopX,StressTopY,StressBottomX,StressBottomY,"
                "StrainEnergyTop,StrainEnergyBottom,TopXIntegral" );
        aParameterLists.set( "Field_Type",
                "NODAL,NODAL,NODAL,NODAL,"
                "ELEMENTAL_AVG,ELEMENTAL_AVG,ELEMENTAL_AVG,ELEMENTAL_AVG,"
                "GLOBAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names",
                "IQIDispTopX,IQIDispTopY,IQIDispBottomX,IQIDispBottomY,"
                "IQIStressTopX,IQIStressTopY,IQIStressBottomX,IQIStressBottomY,"
                "IQIStrainEnergyTop,IQIStrainEnergyBottom,IQITopXIntegral" );

        // Write physical time to a single file with a stable name.
        aParameterLists.set( "Save_Frequency", 1 );
        aParameterLists.set( "Time_Offset", 0.0 );
    }

    /* ---------------------------------------------------------------------------------------------- */

    void MORISGENERALParameterList( Module_Parameter_Lists & ) {}

}    // namespace moris
#ifdef __cplusplus
}
#endif
