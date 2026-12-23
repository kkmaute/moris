/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * Shallow_Arch_Snap_Through.cpp
 *
 */

#include <cmath>
#include <string>
#include <utility>

#include "moris_typedefs.hpp"
#include "cl_Bitset.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "linalg_typedefs.hpp"
#include "parameters.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Enums.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "cl_TSA_Time_Solver.hpp"

// The EXA driver selects the fixed load and resolution before loading the input.
#ifdef MORIS_SHALLOW_ARCH_DRIVER
extern "C" {
extern moris::uint gArchElementsX;
extern moris::uint gArchElementsY;
extern moris::uint gArchTimeSteps;
extern moris::real gArchFinalTime;
extern moris::real gArchPressure;
}
#else
// Standalone inputs run the snapping case without EXA driver symbols.
moris::uint gArchElementsX = 32;
moris::uint gArchElementsY = 9;
moris::uint gArchTimeSteps = 300;
moris::real gArchFinalTime = 30.0;
moris::real gArchPressure  = 2.0e-4;
#endif

extern "C" {
namespace moris
{
    /* ------------------------------------------------------------------------ */
    // Ramm's clamped circular arch, scaled by R=100 and E=1e7.
    // Only the symmetric right half is modeled; all geometry is referential.

    constexpr real tRadius             = 1.0;
    constexpr real tCenterY            = -0.96;
    constexpr real tHalfSpan           = 0.28;
    constexpr real tArchThickness      = 0.02;
    constexpr real tWidth              = 0.01;
    constexpr sint tInterpolationOrder = 2;

    const Vector< real > tDomainDims   = { 0.30, 0.085 };
    const Vector< real > tDomainOffset = { 0.0, -0.023 };

    /* ------------------------------------------------------------------------ */
    // Phase 0 is solid; phases 1/2/3 are inner, outer and end voids.
    // The cut end is clamped; x=0 enforces symmetry only in UX.

    const std::string tBulkSetName     = "HMR_dummy_n_p0,HMR_dummy_c_p0";
    const std::string tClampSetName    = "iside_b0_0_b1_3";
    const std::string tSymmetrySetName = "SideSet_4_n_p0,SideSet_4_c_p0";
    const std::string tTractionSetName = "iside_b0_0_b1_2";
    const std::string tGhostSetName    = "ghost_p0";

    /* ------------------------------------------------------------------------ */
    // Plane-stress StVK elasticity with reference inertia; E=rho=R=1.
    // Consequently physical time is R*sqrt(rho/E) times the reported time.

    const std::string tYoungsModulus = "1.0";
    const std::string tPoissonRatio  = "0.25";
    const std::string tClampPenalty  = "100.0";
    const std::string tGhostPenalty  = "0.001";

    constexpr real    tNLA_rel_res_norm_drop = 1e-9;
    constexpr real    tNLA_tot_res_norm      = 1e-14;
    constexpr sint    tNLA_max_iter          = 30;
    const std::string tOutputFileName        = "Shallow_Arch_Snap_Through.exo";

    /* ------------------------------------------------------------------------ */
    // Keep different void regions separate to identify the loaded cut surface.

    uint
    ArchPhase( const Bitset< 3 >& aSigns )
    {
        if ( aSigns.test( 2 ) )
        {
            return 3;
        }

        if ( !aSigns.test( 0 ) )
        {
            return 1;
        }

        return aSigns.test( 1 ) ? 2 : 0;
    }

    /* ------------------------------------------------------------------------ */
    // Property callbacks.

    void
    Constant( Matrix< DDRMat >&         aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            fem::Field_Interpolator_Manager* )
    {
        aPropMatrix = aParameters( 0 );
    }

    /* ------------------------------------------------------------------------ */

    void
    StepTraction( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        const Matrix< DDRMat > tCoordinates   = aFIManager->get_IG_geometry_interpolator()->valx();
        const real             tX             = tCoordinates( 0 );
        const real             tY             = tCoordinates( 1 ) - tCenterY;
        const real             tRadiusAtPoint = std::sqrt( tX * tX + tY * tY );

        // Dead nominal traction acts inward along the reference radial normal.
        // It remains fixed during deformation, unlike follower pressure.
        aPropMatrix = { { -gArchPressure * tX / tRadiusAtPoint },
            { -gArchPressure * tY / tRadiusAtPoint } };
    }

    /* ------------------------------------------------------------------------ */
    // Endpoint velocity is reconstructed from committed DG history, rather
    // than using gradt(u). FEM IQIs perform every spatial integration.

    void
    EndpointDiagnostics( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        auto*      tFI    = aFIManager->get_field_interpolators_for_type( MSI::Dof_Type::UX );
        const uint tSpace = tFI->get_number_of_space_bases();
        MORIS_ERROR( tFI->get_number_of_time_bases() == 2,
                "Shallow-arch diagnostics require two DG(1) displacement traces." );

        const Matrix< DDRMat > tShape = tFI->NBuild()( { 0, 0 }, { 0, tSpace - 1 } )
                                      + tFI->NBuild()( { 0, 0 }, { tSpace, 2 * tSpace - 1 } );
        const Matrix< DDRMat >& tTimes    = aFIManager->get_IP_geometry_interpolator()->get_time_coeff();
        const real              tDuration = tTimes( 1 ) - tTimes( 0 );
        MORIS_ERROR( tDuration > 0.0, "Shallow-arch slab duration must be positive." );

        Matrix< DDRMat > tPrevious( tSpace, 2, 0.0 );
        if ( tTimes( 0 ) > 0.0 )
        {
            auto* tPreviousManager = aFIManager->get_field_interpolator_manager_previous();
            MORIS_ERROR( tPreviousManager != nullptr, "Shallow-arch diagnostics require previous-slab data." );
            auto* tPreviousFI = tPreviousManager->get_field_interpolators_for_type( MSI::Dof_Type::UX );
            tPrevious         = tPreviousFI->get_coeff()( { tSpace, 2 * tSpace - 1 }, { 0, 1 } );
        }

        const Matrix< DDRMat > tVelocity     = tShape * ( -3.0 * tFI->get_coeff()( { 0, tSpace - 1 }, { 0, 1 } ) + tFI->get_coeff()( { tSpace, 2 * tSpace - 1 }, { 0, 1 } ) + 2.0 * tPrevious ) / tDuration;
        const real             tSpeedSquared = tVelocity( 0 ) * tVelocity( 0 ) + tVelocity( 1 ) * tVelocity( 1 );

        // Components: reference area density, displacement integral, kinetic energy.
        aPropMatrix = { { 1.0 }, { tFI->val()( 1 ) }, { 0.5 * tWidth * tSpeedSquared } };
    }

    /* ------------------------------------------------------------------------ */

    void
    DeformationDeterminant(
            Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        const Matrix< DDRMat >& tGradient =
                aFIManager->get_field_interpolators_for_type( MSI::Dof_Type::UX )->gradx( 1 );
        aPropMatrix = { { ( 1.0 + tGradient( 0, 0 ) ) * ( 1.0 + tGradient( 1, 1 ) )
                          - tGradient( 1, 0 ) * tGradient( 0, 1 ) } };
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
        aParameterLists.set( "number_of_elements_per_dimension", Vector< uint >{ gArchElementsX, gArchElementsY } );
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
        aParameterLists.set( "number_of_phases", 4 );
        aParameterLists.set( "phase_function_name", "ArchPhase" );

        // Two concentric level sets bound the arch thickness independently
        // of the Cartesian mesh. The third cuts its inclined clamped end.
        for ( real tCircleRadius : { tRadius - 0.5 * tArchThickness, tRadius + 0.5 * tArchThickness } )
        {
            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
            aParameterLists.set( "center_x", 0.0 );
            aParameterLists.set( "center_y", tCenterY );
            aParameterLists.set( "radius", tCircleRadius );
        }

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
        aParameterLists.set( "center_x", tHalfSpan );
        aParameterLists.set( "center_y", 0.0 );
        aParameterLists.set( "normal_x", -tCenterY );
        aParameterLists.set( "normal_y", -tHalfSpan );
    }

    /* ------------------------------------------------------------------------ */

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.hack_for_legacy_fem();

        // Material, reference initial state and loading properties.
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
        aParameterLists.set( "property_name", "Traction" );
        aParameterLists.set( "value_function", "StepTraction" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Rho" );
        aParameterLists.set( "function_parameters", "1.0" );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Thickness" );
        aParameterLists.set( "function_parameters", std::to_string( tWidth ) );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "SymmetrySelect" );
        aParameterLists.set( "function_parameters", "1.0,0.0;0.0,0.0" );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Diagnostics" );
        aParameterLists.set( "value_function", "EndpointDiagnostics" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "DetF" );
        aParameterLists.set( "value_function", "DeformationDeterminant" );

        // Finite rotations and strains are essential for traversing snap-through.
        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
        aParameterLists.set( "constitutive_name", "Elasticity" );
        aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF );
        aParameterLists.set( "model_type", fem::Model_Type::PLANE_STRESS );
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
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_NON_LINEAR_BULK_PF );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tBulkSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "leader_constitutive_models", "Elasticity,ElastLinIso" );
        aParameterLists.set( "leader_properties", "Thickness,Thickness" );

        // The cut end is fully clamped. At the crown, symmetry constrains UX
        // only, leaving the vertical displacement free throughout the motion.
        for ( uint tBoundary = 0; tBoundary < 2; ++tBoundary )
        {
            aParameterLists( FEM::IWG ).add_parameter_list();
            aParameterLists.set( "IWG_name", tBoundary == 0 ? "Clamp" : "Symmetry" );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "mesh_set_names", tBoundary == 0 ? tClampSetName : tSymmetrySetName );
            aParameterLists.set( "time_dg", true );
            aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
            aParameterLists.set( "leader_constitutive_models", "Elasticity,ElastLinIso" );
            aParameterLists.set( "leader_properties", tBoundary == 0 ? "Zero,Dirichlet;Thickness,Thickness" : "Zero,Dirichlet;Thickness,Thickness;SymmetrySelect,Select" );
            aParameterLists.set( "stabilization_parameters", "ClampPenalty,DirichletNitsche" );
        }

        // The load is applied suddenly at t=0 and held through the entire trajectory.
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Tractions" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tTractionSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
        aParameterLists.set( "leader_properties", "Traction,Traction;Thickness,Thickness" );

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
        aParameterLists.set( "leader_properties", "Thickness,Thickness" );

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
        aParameterLists.set( "leader_properties", "Rho,Density;Thickness,Thickness;Zero,InitialDisplacement;Zero,InitialVelocity" );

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

        // Each global IQI is evaluated at every outgoing endpoint on the
        // inertia set, where committed previous-slab coefficients are available.
        const Vector< std::string > tDiagnosticNames = { "Area", "IntegralUY", "KineticEnergy" };
        for ( uint tComponent = 0; tComponent < tDiagnosticNames.size(); ++tComponent )
        {
            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", tDiagnosticNames( tComponent ) );
            aParameterLists.set( "IQI_type", fem::IQI_Type::PROPERTY );
            aParameterLists.set( "leader_properties", "Diagnostics,Property" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "vectorial_field_index", static_cast< sint >( tComponent ) );
            aParameterLists.set( "time_continuity", true );
            aParameterLists.set( "mesh_set_names", tBulkSetName );
        }

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "StrainEnergy" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::STRAIN_ENERGY_NL );
        aParameterLists.set( "leader_constitutive_models", "Elasticity,Elast" );
        aParameterLists.set( "leader_properties", "Thickness,Select" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "time_continuity", true );
        aParameterLists.set( "mesh_set_names", tBulkSetName );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "DetF" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::PROPERTY );
        aParameterLists.set( "leader_properties", "DetF,Property" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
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
        aParameterLists.set( "NLA_hard_break", true );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "TSA_Num_Time_Steps", static_cast< sint >( gArchTimeSteps ) );
        aParameterLists.set( "TSA_Time_Frame", gArchFinalTime );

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

        aParameterLists.set( "Field_Names", "UX,UY,DetF,Area,IntegralUY,KineticEnergy,StrainEnergy" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,NODAL,GLOBAL,GLOBAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names", "UX,UY,DetF,Area,IntegralUY,KineticEnergy,StrainEnergy" );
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
