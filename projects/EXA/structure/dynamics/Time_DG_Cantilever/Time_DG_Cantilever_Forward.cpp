/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * Time_DG_Cantilever_Forward.cpp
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

// The driver selects each regression configuration before loading this input.
// Standalone input builds retain the same linear manufactured-solution defaults.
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
// Standalone external inputs supply defaults without EXA driver symbols.
bool        gDGNonlinear  = false;
moris::uint gDGTimeSteps  = 6;
moris::real gDGFinalTime  = 0.3;
moris::real gDGBeamHeight = 0.43;
moris::real gDGDensity    = 1.0;
moris::real gDGAmplitude  = 0.025;
#endif

extern "C" {
namespace moris
{
    /* ------------------------------------------------------------------------ */
    // Geometry and interpolation: the horizontal level set cuts a Q2 background.

    constexpr real tLength             = 3.0;
    constexpr sint tInterpolationOrder = 2;

    const Vector< uint > tNumElemsPerDim = { 12, 4 };
    const Vector< real > tDomainDims     = { tLength, 0.8 };
    const Vector< real > tDomainOffset   = { 0.0, 0.0 };

    /* ------------------------------------------------------------------------ */
    // Phase 0 is the only active material. Apply reference tractions on every
    // unclamped boundary, including the level-set-cut upper surface.

    const std::string tBulkSetName     = "HMR_dummy_n_p0,HMR_dummy_c_p0";
    const std::string tClampSetName    = "SideSet_4_n_p0,SideSet_4_c_p0";
    const std::string tTractionSetName = "SideSet_1_n_p0,SideSet_1_c_p0,SideSet_2_n_p0,SideSet_2_c_p0,iside_b0_0_b1_1";
    const std::string tGhostSetName    = "ghost_p0";

    /* ------------------------------------------------------------------------ */
    // Lamé constants used by the manufactured loads correspond to the same
    // Young's modulus and Poisson ratio supplied to both constitutive models.

    constexpr real    tMu            = 3.0;
    constexpr real    tLambda        = 5.0;
    const std::string tYoungsModulus = "7.875";
    const std::string tPoissonRatio  = "0.3125";
    const std::string tClampPenalty  = "100.0";
    const std::string tGhostPenalty  = "0.01";

    /* ------------------------------------------------------------------------ */
    // Common solve tolerances and output for both material-model regressions.

    constexpr real    tNLA_rel_res_norm_drop = 1e-11;
    constexpr real    tNLA_tot_res_norm      = 1e-12;
    constexpr sint    tNLA_max_iter          = 30;
    const std::string tOutputFileName        = "Time_DG_Cantilever_Forward.exo";

    /* ------------------------------------------------------------------------ */
    // Property callbacks for the exact motion u=(0,-a*x^2*t).

    void
    Constant( Matrix< DDRMat >&         aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            fem::Field_Interpolator_Manager* )
    {
        aPropMatrix = aParameters( 0 );
    }

    /* ------------------------------------------------------------------------ */

    void
    InitialVelocity( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        const real tX = aFIManager->get_IP_geometry_interpolator()->valx()( 0 );

        aPropMatrix = { { 0.0 }, { -gDGAmplitude * tX * tX } };
    }

    /* ------------------------------------------------------------------------ */

    void
    BodyLoad( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        // Manufactured u=(0,-a*x^2*t), with zero acceleration and det(F)=1.
        const real tTime               = aFIManager->get_IP_geometry_interpolator()->valt()( 0 );
        const real tX                  = aFIManager->get_IP_geometry_interpolator()->valx()( 0 );
        const real tShear              = -2.0 * gDGAmplitude * tX * tTime;
        const real tElasticCoefficient = 0.5 * tLambda + tMu;

        aPropMatrix = { { gDGNonlinear ? 4.0 * tElasticCoefficient * gDGAmplitude * tTime * tShear : 0.0 },
            { 2.0 * gDGAmplitude * tTime * ( tMu + ( gDGNonlinear ? 3.0 * tElasticCoefficient * tShear * tShear : 0.0 ) ) } };
    }

    /* ------------------------------------------------------------------------ */

    void
    ManufacturedTraction( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        const real tX                  = aFIManager->get_IP_geometry_interpolator()->valx()( 0 );
        const real tTime               = aFIManager->get_IP_geometry_interpolator()->valt()( 0 );
        const real tShear              = -2.0 * gDGAmplitude * tX * tTime;
        const real tElasticCoefficient = 0.5 * tLambda + tMu;

        Matrix< DDRMat > tPiolaStress = { { 0.0, tMu * tShear }, { tMu * tShear, 0.0 } };

        if ( gDGNonlinear )
        {
            tPiolaStress( 0, 0 ) = tElasticCoefficient * tShear * tShear;
            tPiolaStress( 1, 0 ) += tElasticCoefficient * tShear * tShear * tShear;
            tPiolaStress( 1, 1 ) = tElasticCoefficient * tShear * tShear;
        }

        aPropMatrix = tPiolaStress * aFIManager->get_IG_geometry_interpolator()->get_normal();
    }

    /* ------------------------------------------------------------------------ */
    // Preserve the outgoing trace from every completed time slab.

    bool
    OutputCriterion( tsa::Time_Solver* )
    {
        return true;
    }

    /* ------------------------------------------------------------------------ */

    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", false );
    }

    /* ------------------------------------------------------------------------ */

    void
    HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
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

        // Moving the horizontal interface changes the active beam height.
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
        aParameterLists.set( "center_x", 0.0 );
        aParameterLists.set( "center_y", gDGBeamHeight );

        aParameterLists.set( "normal_x", 0.0 );
        aParameterLists.set( "normal_y", 1.0 );
    }

    /* ------------------------------------------------------------------------ */

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.hack_for_legacy_fem();

        // Material, initial-state and manufactured-load properties.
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
        aParameterLists.set( "property_name", "InitialV" );
        aParameterLists.set( "function_parameters", "0.0;0.0" );
        aParameterLists.set( "value_function", "InitialVelocity" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Body" );
        aParameterLists.set( "function_parameters", "0.0;0.0" );
        aParameterLists.set( "value_function", "BodyLoad" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Traction" );
        aParameterLists.set( "function_parameters", "0.0;0.0" );
        aParameterLists.set( "value_function", "ManufacturedTraction" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Rho" );
        aParameterLists.set( "function_parameters", std::to_string( gDGDensity ) );
        aParameterLists.set( "value_function", "Constant" );

        // Select linear elasticity or StVK with the same plane-strain constants.
        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
        aParameterLists.set( "constitutive_name", "Elasticity" );
        aParameterLists.set( "constitutive_type", gDGNonlinear ? fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF : fem::Constitutive_Type::STRUC_LIN_ISO );
        aParameterLists.set( "model_type", fem::Model_Type::PLANE_STRAIN );
        aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
        aParameterLists.set( "properties", "Youngs,YoungsModulus;Poisson,PoissonRatio" );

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

        // Spatial residuals share the DG weak/collocation time treatment.
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Bulk" );
        aParameterLists.set( "IWG_type", gDGNonlinear ? fem::IWG_Type::STRUC_NON_LINEAR_BULK_PF : fem::IWG_Type::STRUC_LINEAR_BULK );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tBulkSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "leader_constitutive_models", "Elasticity,ElastLinIso" );
        aParameterLists.set( "leader_properties", "Body,Load" );

        // Enforce the zero displacement at x=0 with symmetric Nitsche.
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

        // The manufactured first Piola traction acts on reference normals.
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Tractions" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tTractionSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
        aParameterLists.set( "leader_properties", "Traction,Traction" );

        // Stabilize the displacement extension across cut-cell ghost faces.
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

        // Reference inertia supplies the initial velocity and inter-slab coupling;
        // it is a time-side term and is not wrapped as a spatial DG residual.
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Inertia" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::TIME_DG_MASS );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tBulkSetName );
        aParameterLists.set( "time_dg", false );
        aParameterLists.set( "time_continuity", true );
        aParameterLists.set( "leader_properties", "Rho,Density;Zero,InitialDisplacement;InitialV,InitialVelocity" );

        // VIS component ordering is UX followed by UY.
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

        // Sample the displacement integral and beam volume at the final endpoint.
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
    }

    /* ------------------------------------------------------------------------ */

    void
    SOLParameterList( Module_Parameter_Lists& aParameterLists )
    {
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

        // DG(1) keeps two displacement time bases per component. Velocity is
        // reconstructed from the slab history rather than solved as a DOF.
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
