/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt in the MORIS root.
 *
 *------------------------------------------------------------------------------------
 *
 * Toss_Ruler.cpp
 *
 */

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "linalg_typedefs.hpp"
#include "parameters.hpp"
#include "cl_FEM_Enums.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "fn_trans.hpp"

// The EXA driver selects the fixed regression or full-flight configuration.
// Standalone builds supply the full-flight defaults without driver symbols.
#ifdef MORIS_TOSS_DRIVER
extern "C" {
extern moris::uint gTossElementsX;
extern moris::uint gTossElementsY;
extern moris::uint gTossTimeSteps;
extern moris::real gTossFinalTime;
}
#else
// The standalone input runs the full flight without EXA driver symbols.
moris::uint gTossElementsX = 30;
moris::uint gTossElementsY = 4;
moris::uint gTossTimeSteps = 800;
moris::real gTossFinalTime = 0.04;
#endif

extern "C" {
namespace moris
{
    /* ------------------------------------------------------------------------ */
    // Fitted free body: one active material, with no supports or ghost penalty.

    const std::string tBulkSetName   = "HMR_dummy_n_p0,HMR_dummy_c_p0";
    constexpr real    tLength        = 0.3;
    constexpr real    tHeight        = 0.06;
    constexpr real    tThickness     = 0.002;
    constexpr real    tPulseDuration = 0.004;
    constexpr real    tPeakLineLoad  = 4.0e4;

    constexpr sint tInterpolationOrder = 2;
    constexpr real tDensity            = 7800.0;
    constexpr real tMass               = tDensity * tThickness * tLength * tHeight;

    /* ------------------------------------------------------------------------ */
    // Material, nonlinear solve and output settings common to both configurations.

    const std::string tYoungsModulus         = "2.06e11";
    const std::string tPoissonRatio          = "0.0";
    constexpr real    tNLA_rel_res_norm_drop = 1.0e-9;
    constexpr real    tNLA_tot_res_norm      = 1.0e-10;
    constexpr sint    tNLA_max_iter          = 30;
    const std::string tOutputFileName        = "Toss_Ruler.exo";

    /* ------------------------------------------------------------------------ */
    // Property callbacks.

    void
    Constant( Matrix< DDRMat >&         aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            fem::Field_Interpolator_Manager* )
    {
        aPropMatrix = aParameters( 0 );
    }

    // Loads are dead nominal tractions on the reference end faces. The line
    // resultant R(t) [N/m of extrusion] is converted to traction by dividing by
    // the in-plane height; the Neumann IWG applies the extrusion thickness.
    void
    TossTraction( Matrix< DDRMat >&          aPropMatrix,
            Vector< Matrix< DDRMat > >&      aParameters,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        const real tTime      = aFIManager->get_IP_geometry_interpolator()->valt()( 0 );
        const real tAmplitude = std::max( 0.0, 1.0 - std::abs( 2.0 * tTime / tPulseDuration - 1.0 ) );

        aPropMatrix = { { 0.0 }, { aParameters( 0 )( 0 ) * tPeakLineLoad * tAmplitude / tHeight } };
    }

    // Export the incoming displacement trace alongside the outgoing one.
    // Together with the preceding outgoing trace it permits reconstruction of
    // the committed endpoint velocity; gradt(u) is not that velocity.
    void
    IncomingDisplacement( Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        auto*                  tFI    = aFIManager->get_field_interpolators_for_type( MSI::Dof_Type::UX );
        const uint             tSpace = tFI->get_number_of_space_bases();
        const Matrix< DDRMat > tShape = tFI->NBuild()( { 0, 0 }, { 0, tSpace - 1 } )
                                      + tFI->NBuild()( { 0, 0 }, { tSpace, 2 * tSpace - 1 } );

        aPropMatrix = trans( tShape * tFI->get_coeff()( { 0, tSpace - 1 }, { 0, 1 } ) );
    }

    /* ------------------------------------------------------------------------ */
    // Global PROPERTY IQIs integrate these reference-area densities at the
    // outgoing endpoint. Their component order matches the VIS global fields.
    // FEM owns spatial quadrature and parallel assembly; no Exodus reintegration
    // or global reconstruction of duplicated VIS nodes is required.

    void
    FlightDiagnostics(
            Matrix< DDRMat >& aPropMatrix,
            Vector< Matrix< DDRMat > >&,
            fem::Field_Interpolator_Manager* aFIManager )
    {
        auto*      tFI    = aFIManager->get_field_interpolators_for_type( MSI::Dof_Type::UX );
        const uint tSpace = tFI->get_number_of_space_bases();
        MORIS_ERROR( tFI->get_number_of_time_bases() == 2,
                "Toss-ruler diagnostics require the two DG(1) displacement traces." );

        // Sum the two temporal shape blocks to retain only spatial weights.
        // The committed endpoint velocity is (-3*qIncoming+qOutgoing+2*qPrevious)/dt,
        // not gradt(u). Initial displacement is zero in this free-body example.
        const Matrix< DDRMat > tShape = tFI->NBuild()( { 0, 0 }, { 0, tSpace - 1 } )
                                      + tFI->NBuild()( { 0, 0 }, { tSpace, 2 * tSpace - 1 } );

        Matrix< DDRMat > tPreviousDisplacement( tSpace, 2, 0.0 );

        auto*                   tGeometry         = aFIManager->get_IP_geometry_interpolator();
        const Matrix< DDRMat >& tTimeCoefficients = tGeometry->get_time_coeff();
        const real              tStartTime        = tTimeCoefficients( 0 );
        const real              tDuration         = tTimeCoefficients( 1 ) - tStartTime;

        MORIS_ERROR( tDuration > 0.0, "Toss-ruler diagnostics require a positive slab duration." );

        if ( tStartTime > 0.0 )
        {
            auto* tPreviousManager = aFIManager->get_field_interpolator_manager_previous();
            MORIS_ERROR( tPreviousManager != nullptr,
                    "Toss-ruler history IQIs require a previous-slab field manager." );
            auto* tPreviousFI     = tPreviousManager->get_field_interpolators_for_type( MSI::Dof_Type::UX );
            tPreviousDisplacement = tPreviousFI->get_coeff()( { tSpace, 2 * tSpace - 1 }, { 0, 1 } );
        }

        const Matrix< DDRMat > tVelocityCoefficients =
                ( -3.0 * tFI->get_coeff()( { 0, tSpace - 1 }, { 0, 1 } )
                        + tFI->get_coeff()( { tSpace, 2 * tSpace - 1 }, { 0, 1 } )
                        + 2.0 * tPreviousDisplacement )
                / tDuration;
        const Matrix< DDRMat > tVelocity     = tShape * tVelocityCoefficients;
        const Matrix< DDRMat > tDisplacement = tFI->val();
        const Matrix< DDRMat > tPosition     = trans( tGeometry->valx() ) + tDisplacement;
        const real             tMassPerArea  = tDensity * tThickness;

        aPropMatrix = { { tMassPerArea * tPosition( 0 ) / tMass },
            { tMassPerArea * tPosition( 1 ) / tMass },
            { tMassPerArea * tVelocity( 0 ) },
            { tMassPerArea * tVelocity( 1 ) },
            { tMassPerArea * ( tPosition( 0 ) * tVelocity( 1 ) - tPosition( 1 ) * tVelocity( 0 ) ) },
            { 0.5 * tMassPerArea * ( tVelocity( 0 ) * tVelocity( 0 ) + tVelocity( 1 ) * tVelocity( 1 ) ) } };
    }

    /* ------------------------------------------------------------------------ */
    // A nodal PROPERTY IQI checks orientation without adding a second spatial
    // integration path. Its reported minimum is over exported VIS nodes.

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
        aParameterLists.set( "number_of_elements_per_dimension", Vector< uint >{ gTossElementsX, gTossElementsY } );
        aParameterLists.set( "domain_dimensions", Vector< real >{ tLength, tHeight } );
        aParameterLists.set( "domain_offset", Vector< real >{ 0.0, -0.5 * tHeight } );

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
        aParameterLists.set( "ghost_stab", false );
    }

    /* ------------------------------------------------------------------------ */

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // A line outside the fitted beam leaves a single active phase. No cut
        // cells, ghost penalty, supports or artificial springs affect flight.
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
        aParameterLists.set( "center_x", 0.0 );
        aParameterLists.set( "center_y", 2.0 * tHeight );
        aParameterLists.set( "normal_x", 0.0 );
        aParameterLists.set( "normal_y", 1.0 );
    }

    /* ------------------------------------------------------------------------ */

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.hack_for_legacy_fem();

        // Material, initial-state, load and output properties.
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Youngs" );
        aParameterLists.set( "function_parameters", tYoungsModulus );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Poisson" );
        aParameterLists.set( "function_parameters", tPoissonRatio );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Density" );
        aParameterLists.set( "function_parameters", std::to_string( tDensity ) );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Thickness" );
        aParameterLists.set( "function_parameters", std::to_string( tThickness ) );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Zero" );
        aParameterLists.set( "function_parameters", "0.0;0.0" );
        aParameterLists.set( "value_function", "Constant" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "LeftPulse" );
        aParameterLists.set( "function_parameters", "1.0" );
        aParameterLists.set( "value_function", "TossTraction" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "RightPulse" );
        aParameterLists.set( "function_parameters", "-0.5" );
        aParameterLists.set( "value_function", "TossTraction" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Incoming" );
        aParameterLists.set( "function_parameters", "0.0" );
        aParameterLists.set( "value_function", "IncomingDisplacement" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "Flight" );
        aParameterLists.set( "function_parameters", "0.0" );
        aParameterLists.set( "value_function", "FlightDiagnostics" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "DetF" );
        aParameterLists.set( "function_parameters", "0.0" );
        aParameterLists.set( "value_function", "DeformationDeterminant" );

        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
        aParameterLists.set( "constitutive_name", "Elasticity" );
        aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF );
        aParameterLists.set( "model_type", fem::Model_Type::PLANE_STRESS );
        aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
        aParameterLists.set( "properties", "Youngs,YoungsModulus;Poisson,PoissonRatio" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Bulk" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_NON_LINEAR_BULK_PF );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tBulkSetName );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "leader_constitutive_models", "Elasticity,ElastLinIso" );
        aParameterLists.set( "leader_properties", "Thickness,Thickness" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "LeftEnd" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", "SideSet_4_n_p0,SideSet_4_c_p0" );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
        aParameterLists.set( "leader_properties", "LeftPulse,Traction;Thickness,Thickness" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "RightEnd" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", "SideSet_2_n_p0,SideSet_2_c_p0" );
        aParameterLists.set( "time_dg", true );
        aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
        aParameterLists.set( "leader_properties", "RightPulse,Traction;Thickness,Thickness" );

        // Consistent mass makes the free-body transient operator invertible.
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "Inertia" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::TIME_DG_MASS );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "mesh_set_names", tBulkSetName );
        aParameterLists.set( "time_dg", false );
        aParameterLists.set( "time_continuity", true );
        aParameterLists.set( "leader_properties", "Density,Density;Thickness,Thickness;Zero,InitialDisplacement;Zero,InitialVelocity" );

        // Retain the original outgoing/incoming displacement fields for plotting.
        for ( uint tComponentIndex = 0; tComponentIndex < 2; ++tComponentIndex )
        {
            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", tComponentIndex == 0 ? "UX" : "UY" );
            aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
            aParameterLists.set( "dof_quantity", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "vectorial_field_index", static_cast< sint >( tComponentIndex ) );
            aParameterLists.set( "mesh_set_names", tBulkSetName );

            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", tComponentIndex == 0 ? "IncomingUX" : "IncomingUY" );
            aParameterLists.set( "IQI_type", fem::IQI_Type::PROPERTY );
            aParameterLists.set( "leader_properties", "Incoming,Property" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "vectorial_field_index", static_cast< sint >( tComponentIndex ) );
            aParameterLists.set( "mesh_set_names", tBulkSetName );
        }

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "FinalArea" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        // The endpoint-only set still needs the displacement interpolation map
        // when the solver traverses all equation sets during assembly.
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "time_boundary", true );
        aParameterLists.set( "time_final", gTossFinalTime );
        aParameterLists.set( "mesh_set_names", tBulkSetName );

        // These IQIs share the inertia set's previous-slab coefficients. VIS
        // evaluates the spatial integrals at the outgoing endpoint of each slab.
        const Vector< std::string > tFlightIQINames = {
            "CenterX", "CenterY", "MomentumX", "MomentumY", "AngularMomentum", "KineticEnergy"
        };
        for ( uint tComponentIndex = 0; tComponentIndex < tFlightIQINames.size(); ++tComponentIndex )
        {
            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", tFlightIQINames( tComponentIndex ) );
            aParameterLists.set( "IQI_type", fem::IQI_Type::PROPERTY );
            aParameterLists.set( "leader_properties", "Flight,Property" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "vectorial_field_index", static_cast< sint >( tComponentIndex ) );
            aParameterLists.set( "time_continuity", true );
            aParameterLists.set( "mesh_set_names", tBulkSetName );
        }

        // Reuse the active plane-stress constitutive model for stored energy.
        // Select scales both pointwise VIS and assembled IQI values by thickness.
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

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "TSA_Num_Time_Steps", static_cast< sint >( gTossTimeSteps ) );
        aParameterLists.set( "TSA_Time_Frame", gTossFinalTime );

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

        aParameterLists.set( "Field_Names",
                "UX,UY,IncomingUX,IncomingUY,DetF,FinalArea,CenterX,CenterY,"    //
                "MomentumX,MomentumY,AngularMomentum,KineticEnergy,StrainEnergy" );
        aParameterLists.set( "Field_Type",
                "NODAL,NODAL,NODAL,NODAL,NODAL,GLOBAL,"    //
                "GLOBAL,GLOBAL,GLOBAL,GLOBAL,GLOBAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names",
                "UX,UY,IncomingUX,IncomingUY,DetF,FinalArea,CenterX,CenterY,"    //
                "MomentumX,MomentumY,AngularMomentum,KineticEnergy,StrainEnergy" );

        // Save every slab for the IQI-based energy and momentum histories.
        aParameterLists.set( "Save_Frequency", 1 );
    }
}    // namespace moris
}    // extern "C"
