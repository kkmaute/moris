/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * Time_DG_Cantilever_Sensitivity.cpp
 *
 */

#include <cmath>
#include <string>
#include <utility>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "linalg_typedefs.hpp"
#include "parameters.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Enums.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "cl_TSA_Time_Solver.hpp"

// The EXA driver sets these globals before loading the input. Standalone input
// builds retain the same default linear, six-slab regression configuration.
#ifdef MORIS_DG_CANTILEVER_DRIVER
extern "C" {
extern bool        gDGNonlinear;
extern moris::uint gDGTimeSteps;
extern moris::real gDGFinalTime;
extern moris::real gDGBeamHeight;
extern moris::real gDGDensity;
extern moris::real gDGAmplitude;
}
#else
bool        gDGNonlinear  = false;
moris::uint gDGTimeSteps  = 6;
moris::real gDGFinalTime  = 0.3;
moris::real gDGBeamHeight = 0.43;
moris::real gDGDensity    = 1.0;
moris::real gDGAmplitude  = 0.15;
#endif

// Optimization callbacks reload this input through its configured target path.
#ifndef MORIS_EXAMPLE_INPUT_LIBRARY
#define MORIS_EXAMPLE_INPUT_LIBRARY "Time_DG_Cantilever_Sensitivity.so"
#endif

extern "C" {
namespace moris
{
    /* ------------------------------------------------------------------------ */
    // Geometry and interpolation: a Q2 background encloses the cut cantilever.

    constexpr real tLength             = 3.0;
    constexpr real tHeightLowerBound   = 0.40;
    constexpr real tHeightUpperBound   = 0.46;
    constexpr sint tInterpolationOrder = 2;

    const Vector< uint > tNumElemsPerDim = { 12, 4 };
    const Vector< real > tDomainDims     = { tLength, 0.8 };
    const Vector< real > tDomainOffset   = { 0.0, 0.0 };

    /* ------------------------------------------------------------------------ */
    // Phase 0 is the only active material; the upper surface is cut by GEN.

    const std::string tBulkSetName  = "HMR_dummy_n_p0,HMR_dummy_c_p0";
    const std::string tClampSetName = "SideSet_4_n_p0,SideSet_4_c_p0";
    const std::string tGhostSetName = "ghost_p0";

    /* ------------------------------------------------------------------------ */
    // Material and stabilization parameters. E and nu correspond to mu=3,
    // lambda=5. The density ADV changes inertia, leaving stiffness/load fixed.

    const std::string tYoungsModulus     = "7.875";
    const std::string tPoissonRatio      = "0.3125";
    const std::string tClampPenalty      = "100.0";
    const std::string tGhostPenalty      = "0.01";
    constexpr real    tDensityLowerBound = 0.8;
    constexpr real    tDensityUpperBound = 1.2;

    /* ------------------------------------------------------------------------ */
    // Nonlinear solve and semi-analytical geometry/material partials. The
    // state adjoint and reconstructed-velocity history derivatives are analytical.

    constexpr real tNLA_rel_res_norm_drop   = 1e-11;
    constexpr real tNLA_tot_res_norm        = 1e-12;
    constexpr sint tNLA_max_iter            = 30;
    constexpr real tSensitivityPerturbation = 1e-6;

    /* ------------------------------------------------------------------------ */
    // Sweep/output settings shared by the linear, nonlinear and single-slab cases.

    const std::string tLibraryName              = MORIS_EXAMPLE_INPUT_LIBRARY;
    const std::string tOutputFileName           = "Time_DG_Cantilever_Sensitivity.exo";
    const std::string tHdf5FileName             = "Time_DG_Cantilever_Sensitivity.hdf5";
    const std::string tFiniteDifferenceEpsilons = "1e-5,5e-6";

    /* ------------------------------------------------------------------------ */
    // Property callbacks.

    void
    Constant( Matrix< DDRMat >&         aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            fem::Field_Interpolator_Manager* )
    {
        aPropMatrix = aParameters( 0 );
    }

    // GEN supplies a scalar density PDV over the active integration mesh.
    void
    Density( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        aPropMatrix = aFIManager->get_field_interpolators_for_type( gen::PDV_Type::DENSITY )->val();
    }

    // Interpolation weights map density-PDV variations to the property value.
    void
    DensityDerivative( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        aPropMatrix = aFIManager->get_field_interpolators_for_type( gen::PDV_Type::DENSITY )->N();
    }

    void
    BodyLoad( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        const real tTime = aFIManager->get_IP_geometry_interpolator()->valt()( 0 );

        // This reference-volume pulse is independent of the density design field.
        aPropMatrix = { { 0.0 }, { -gDGAmplitude * std::sin( 3.14159265358979323846 * tTime / gDGFinalTime ) } };
    }

    // Write every completed slab, including the final-time regression fields.
    bool
    OutputCriterion( tsa::Time_Solver* )
    {
        return true;
    }

    /* ------------------------------------------------------------------------ */
    // Optimization callbacks. GEN orders the criteria as final integral UY,
    // then final volume; all ADV dependence enters through these FEM criteria.

    // The sweep records one inequality constraint: the final beam volume.
    Matrix< DDSMat >
    get_constraint_types()
    {
        return { { 1 } };
    }

    // Criterion 0 is the volume integral of vertical displacement at final time.
    Matrix< DDRMat >
    compute_objectives( const Vector< real >&, const Vector< real >& aCriteria )
    {
        return { { aCriteria( 0 ) } };
    }

    // Criterion 1 is the final beam volume; retain its unscaled physical value.
    Matrix< DDRMat >
    compute_constraints( const Vector< real >&, const Vector< real >& aCriteria )
    {
        return { { aCriteria( 1 ) } };
    }

    // There is no explicit ADV dependence when the FEM criteria are held fixed.
    // The optimization interface adds their sensitivity through the chain rule.
    Matrix< DDRMat >
    compute_dobjective_dadv( const Vector< real >& aADVs, const Vector< real >& )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    // Volume likewise depends on the ADVs only through its FEM criterion.
    Matrix< DDRMat >
    compute_dconstraint_dadv( const Vector< real >& aADVs, const Vector< real >& )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    // Select the displacement criterion in the objective chain rule.
    Matrix< DDRMat >
    compute_dobjective_dcriteria( const Vector< real >&, const Vector< real >& )
    {
        return { { 1.0, 0.0 } };
    }

    // Select the volume criterion in the constraint chain rule.
    Matrix< DDRMat >
    compute_dconstraint_dcriteria( const Vector< real >&, const Vector< real >& )
    {
        return { { 0.0, 1.0 } };
    }

    /* ------------------------------------------------------------------------ */

    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", true );
        aParameterLists.set( "problem", "user_defined" );
        aParameterLists.set( "library", tLibraryName );

        // Compare the adjoint with forward, backward and central differences
        // at both perturbation sizes, using the same two design variables.
        aParameterLists( OPT::ALGORITHMS ).add_parameter_list( opt::Optimization_Algorithm_Type::SWEEP );
        aParameterLists.set( "hdf5_path", tHdf5FileName );
        aParameterLists.set( "num_evaluations_per_adv", "1" );
        aParameterLists.set( "include_bounds", false );
        aParameterLists.set( "finite_difference_type", "all" );
        aParameterLists.set( "finite_difference_epsilons", tFiniteDifferenceEpsilons );
    }

    /* ------------------------------------------------------------------------ */

    void
    HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // Use the same Q2 discretization for geometry, displacement and enrichment.
        aParameterLists.set( "number_of_elements_per_dimension", tNumElemsPerDim );
        aParameterLists.set( "domain_dimensions", tDomainDims );
        aParameterLists.set( "domain_offset", tDomainOffset );

        aParameterLists.set( "lagrange_output_meshes", "0" );
        aParameterLists.set( "lagrange_orders", std::to_string( tInterpolationOrder ) );
        aParameterLists.set( "lagrange_pattern", "0" );

        aParameterLists.set( "bspline_orders", std::to_string( tInterpolationOrder ) );
        aParameterLists.set( "bspline_pattern", "0" );
        aParameterLists.set( "lagrange_to_bspline", "0" );
    }

    /* ------------------------------------------------------------------------ */

    void
    XTKParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // Resolve the beam boundary on the background mesh and stabilize cut cells.
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "enrich_mesh_indices", "0" );

        aParameterLists.set( "ghost_stab", true );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
    }

    /* ------------------------------------------------------------------------ */

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "IQI_types", "FinalUY", "FinalVolume" );

        // Moving this horizontal level set changes beam height and the cut-cell
        // integration geometry. GEN retains the scalar ADV's lower/upper bounds.
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
        aParameterLists.set( "center_x", 0.0 );
        aParameterLists.set( "center_y", tHeightLowerBound, gDGBeamHeight, tHeightUpperBound );
        aParameterLists.set( "normal_x", 0.0 );
        aParameterLists.set( "normal_y", 1.0 );

        // A second scalar ADV controls the density PDV without B-spline
        // discretization; it is requested only by the reference inertia IWG.
        aParameterLists( GEN::GENERAL ).set( "PDV_types", "DENSITY" );
        aParameterLists( GEN::PROPERTIES ).add_parameter_list( gen::Field_Type::CONSTANT );
        aParameterLists.set( "name", "MassDensity" );
        aParameterLists.set( "constant", tDensityLowerBound, gDGDensity, tDensityUpperBound );
        aParameterLists.set( "pdv_type", "DENSITY" );
        aParameterLists.set( "pdv_mesh_set_names", "HMR_dummy_n_p0", "HMR_dummy_c_p0" );
    }

    /* ------------------------------------------------------------------------ */

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.hack_for_legacy_fem();

        // Material, load and initial-state properties.
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Youngs" );
        aParameterLists.set( "function_parameters", tYoungsModulus );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Poisson" );
        aParameterLists.set( "function_parameters", tPoissonRatio );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Zero" );
        aParameterLists.set( "function_parameters", "0.0;0.0" );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Body" );
        aParameterLists.set( "function_parameters", "0.0;0.0" );
        aParameterLists.set( "value_function", "BodyLoad" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Rho" );
        aParameterLists.set( "function_parameters", std::to_string( gDGDensity ) );
        aParameterLists.set( "value_function", "Density" );
        aParameterLists.set( "dv_dependencies", "DENSITY" );
        aParameterLists.set( "dv_derivative_functions", "DensityDerivative" );

        // Both material models use the same plane-strain elastic constants.
        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
        aParameterLists.set( "constitutive_name", "Elasticity" );
        aParameterLists.set( "constitutive_type", gDGNonlinear ? fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF : fem::Constitutive_Type::STRUC_LIN_ISO );
        aParameterLists.set( "model_type", fem::Model_Type::PLANE_STRAIN );
        aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
        aParameterLists.set( "properties", "Youngs,YoungsModulus;Poisson,PoissonRatio" );

        // Symmetric clamp and cut-cell ghost stabilization.
        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "ClampPenalty" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::DIRICHLET_NITSCHE );
        aParameterLists.set( "function_parameters", tClampPenalty );
        aParameterLists.set( "leader_properties", "Youngs,Material" );

        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "GhostPenalty" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::GHOST_DISPL );
        aParameterLists.set( "function_parameters", tGhostPenalty );
        aParameterLists.set( "leader_properties", "Youngs,Material" );

        // All spatial terms receive the same DG weak/collocation time treatment.
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Bulk" );
        aParameterLists.set( "IWG_type", gDGNonlinear ? fem::IWG_Type::STRUC_NON_LINEAR_BULK_PF : fem::IWG_Type::STRUC_LINEAR_BULK );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tBulkSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "leader_constitutive_models", "Elasticity,ElastLinIso" );
        aParameterLists.set( "leader_properties", "Body,Load" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Clamp" );
        aParameterLists.set( "IWG_type", gDGNonlinear ? fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF : fem::IWG_Type::STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tClampSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
        aParameterLists.set( "leader_constitutive_models", "Elasticity,ElastLinIso" );
        aParameterLists.set( "leader_properties", "Zero,Dirichlet" );
        aParameterLists.set( "stabilization_parameters", "ClampPenalty,DirichletNitsche" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Ghost" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::GHOST_NORMAL_FIELD );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tGhostSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "IWG_bulk_type", fem::Element_Type::DOUBLE_SIDESET );
        aParameterLists.set( "follower_dof_dependencies", "UX,UY" );
        aParameterLists.set( "stabilization_parameters", "GhostPenalty,GhostSP" );
        aParameterLists.set( "ghost_order", tInterpolationOrder );

        // Reference inertia carries density dependence and the prescribed rest
        // state. It is a time-side term, not another spatial DG-wrapped IWG.
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Inertia" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::TIME_DG_MASS );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tBulkSetName );
        aParameterLists.set( "time_dg", false );
        aParameterLists.set( "time_continuity", true );
        aParameterLists.set( "leader_properties", "Rho,Density;Zero,InitialDisplacement;Zero,InitialVelocity" );
        aParameterLists.set( "leader_dv_dependencies", "DENSITY" );

        // Nodal fields for visualization; component ordering is UX followed by UY.
        for ( uint tComponentIndex = 0; tComponentIndex < 2; ++tComponentIndex )
        {
            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", tComponentIndex == 0 ? "UX" : "UY" );
            aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
            aParameterLists.set( "dof_quantity", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "vectorial_field_index", static_cast< sint >( tComponentIndex ) );
            aParameterLists.set( "mesh_set_names", tBulkSetName );
        }

        // The objective and constraint sample only the final time boundary.
        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "FinalUY" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "vectorial_field_index", 1 );
        aParameterLists.set( "time_boundary", true );
        aParameterLists.set( "time_final", gDGFinalTime );
        aParameterLists.set( "mesh_set_names", tBulkSetName );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "FinalVolume" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "time_boundary", true );
        aParameterLists.set( "time_final", gDGFinalTime );
        aParameterLists.set( "mesh_set_names", tBulkSetName );

        aParameterLists( FEM::COMPUTATION );
        aParameterLists.set( "is_analytical_forward", true );
        aParameterLists.set( "is_analytical_sensitivity", false );
        aParameterLists.set( "finite_difference_scheme", fem::FDScheme_Type::POINT_3_CENTRAL );
        aParameterLists.set( "finite_difference_perturbation_size", tSensitivityPerturbation );
    }

    /* ------------------------------------------------------------------------ */

    void
    SOLParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // A direct spatial solve keeps the regression independent of Krylov tuning.
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::AMESOS_IMPL );
        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list();

        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "NLA_combined_res_jac_assembly", false );
        aParameterLists.set( "NLA_rel_res_norm_drop", tNLA_rel_res_norm_drop );
        aParameterLists.set( "NLA_tot_res_norm", tNLA_tot_res_norm );
        aParameterLists.set( "NLA_max_iter", tNLA_max_iter );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "TSA_Num_Time_Steps", static_cast< sint >( gDGTimeSteps ) );
        aParameterLists.set( "TSA_Time_Frame", gDGFinalTime );

        // DG(1) retains two temporal displacement bases per component. Velocity
        // is reconstructed from displacement slabs rather than solved as a DOF.
        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", "UX,UY" );
        aParameterLists.set( "TSA_Initialize_Sol_Vec", "UX,0.0;UY,0.0" );
        aParameterLists.set( "TSA_time_level_per_type", "UX,2;UY,2" );
        aParameterLists.set( "TSA_Output_Indices", "0" );
        aParameterLists.set( "TSA_Output_Criteria", "OutputCriterion" );

        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( sol::PreconditionerType::NONE );
    }

    /* ------------------------------------------------------------------------ */

    void
    MSIParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "order_adofs_by_host", false );
    }

    /* ------------------------------------------------------------------------ */

    void
    VISParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", tOutputFileName ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", tBulkSetName );

        aParameterLists.set( "Field_Names", "UX,UY,FinalUY,FinalVolume" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names", "UX,UY,FinalUY,FinalVolume" );
        aParameterLists.set( "Save_Frequency", 1 );
    }

    /* ------------------------------------------------------------------------ */

    void
    MORISGENERALParameterList( Module_Parameter_Lists& )
    {
        // This input uses the default general workflow settings.
    }
}    // namespace moris
}
