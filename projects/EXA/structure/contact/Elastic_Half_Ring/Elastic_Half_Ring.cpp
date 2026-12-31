/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Elastic_Half_Ring.cpp
 *
 */

#include <algorithm>
#include <cmath>
#include <string>

#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_Matrix.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"
#include "parameters.hpp"

//---------------------------------------------------------------

#define F2STR( func ) #func

using moris::fem::IWG_Type;

//---------------------------------------------------------------

// The EXA driver sets the configuration before loading this library. Standalone
// inputs run the full load path with frictionless Mlika contact by default.
#ifdef MORIS_HALF_RING_DRIVER
extern bool        gHalfRingUseSeitz;
extern moris::real gHalfRingFrictionCoefficient;
extern moris::uint gHalfRingNumElements;
extern moris::sint gHalfRingNumLoadSteps;
extern moris::uint gHalfRingNumProcessorsX;
extern moris::uint gHalfRingNumProcessorsY;
#else
bool        gHalfRingUseSeitz            = false;
moris::real gHalfRingFrictionCoefficient = -1.0;
moris::uint gHalfRingNumElements         = 52;
moris::sint gHalfRingNumLoadSteps        = 70;
moris::uint gHalfRingNumProcessorsX      = 0;
moris::uint gHalfRingNumProcessorsY      = 0;
#endif

//---------------------------------------------------------------

#ifdef __cplusplus
extern "C" {
#endif
namespace moris
{
    /* ------------------------------------------ Geometry ------------------------------------------ */

    // Half ring: two bonded shells of equal thickness, open at the top
    real tRingOuterRadius    = 100.0;
    real tRingShellThickness = 5.0;

    // Bottom body: block with its upper surface at y = 0
    real tBottomHeight = 50.0;

    // initial distance between the crown of the ring and the block
    real tInitialGap = 0.5;

    // The upper domain boundary cuts the ring through its center.
    real tRingCenterY = tInitialGap + tRingOuterRadius;

    /* ------------------------------------------- Domain ------------------------------------------- */

    real tDomainWidth  = 260.0;
    real tDomainHeight = tBottomHeight + tInitialGap + tRingOuterRadius;

    // nearly square elements
    uint tNumElemsX = gHalfRingNumElements;
    uint tNumElemsY = std::floor( tDomainHeight / tDomainWidth * tNumElemsX );

    std::string tInterpolationOrder = "2";

    /* ------------------------------------------ Materials ----------------------------------------- */

    // stiff inner shell, soft outer shell and soft block
    real tEmodTopInner = 1.0e+5;
    real tEmodTopOuter = 1.0e+3;
    real tEmodBottom   = 300.0;
    real tPoisson      = 0.3;

    /* ------------------------------------------- Loading ------------------------------------------ */

    // The ends of the ring move down by the gap and the penetration.
    real tPenetration          = 70.0;
    real tVerticalDisplacement = tInitialGap + tPenetration;

    // Number of load steps of unit length for the full displacement. The driver
    // may stop earlier, which does not change the load of the individual steps.
    sint tNumFullLoadSteps = 70;

    /* ------------------------------------------- Contact ------------------------------------------ */

    real tContactStabilization = 1.0;

    // friction coefficient (nonpositive: frictionless) / tangential penalty
    // (nonpositive: use normal penalty) / penalty-only flag / debug flag
    std::string tContactParameters = std::to_string( gHalfRingFrictionCoefficient ) + "/-1.0/0.0/0.0";

    // Ray tracing used to pair the contact surfaces. The ring buckles away from the
    // block, so a short positive limit can remove points that are about to return.
    real tMaxNegativeRayLength = -8.0;
    real tMaxPositiveRayLength = 500.0;

    mtk::Integration_Order tNonconformalIntegrationOrder = mtk::Integration_Order::BAR_6;

    /* ------------------------------------------- Solver ------------------------------------------- */

    sint tMaxIterations  = 30;
    real tRelResNormDrop = 1.0e-9;

    /* ----------------------------------------- Mesh Sets ------------------------------------------ */

    std::string tDomainTopInner = "HMR_dummy_n_p3,HMR_dummy_c_p3";
    std::string tDomainTopOuter = "HMR_dummy_n_p2,HMR_dummy_c_p2";
    std::string tDomainBottom   = "HMR_dummy_n_p1,HMR_dummy_c_p1";
    std::string tDomain         = tDomainTopInner + "," + tDomainTopOuter + "," + tDomainBottom;

    /* ------------------------------------------ File I/O ------------------------------------------ */

    std::string tOutputFileName = "Elastic_Half_Ring.exo";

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

        real tLoadFactor = std::min( 1.0, tTime / tNumFullLoadSteps );

        aPropMatrix = aParameters( 0 ) * tLoadFactor;
    }

    //------------------------------------------------------------------------------

    // Write output for every load step.
    bool Output_Criterion( tsa::Time_Solver * )
    {
        return true;
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### OPT ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void OPTParameterList( Module_Parameter_Lists &aParameterLists )
    {
        // forward analysis only
        aParameterLists.set( "is_optimization_problem", false );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### HMR ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void HMRParameterList( Module_Parameter_Lists &aParameterLists )
    {
        // domain
        aParameterLists.set( "number_of_elements_per_dimension", tNumElemsX, tNumElemsY );
        aParameterLists.set( "domain_dimensions", tDomainWidth, tDomainHeight );
        aParameterLists.set( "domain_offset", -0.5 * tDomainWidth, -tBottomHeight );

        // split the domain as requested; otherwise, HMR chooses the split
        if ( gHalfRingNumProcessorsX > 0 && gHalfRingNumProcessorsY > 0 )
        {
            aParameterLists.set( "processor_decomposition_method", 0 );
            aParameterLists.set( "processor_dimensions", gHalfRingNumProcessorsX, gHalfRingNumProcessorsY );
        }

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
        aParameterLists.set( "refinement_buffer", 2 );
        aParameterLists.set( "staircase_buffer", 2 );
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
        // The bits of the phase table index tell whether a point is outside of the inner
        // circle (8), the middle circle (4) and the outer circle (2), and above the block (1).
        Matrix< DDUMat > tPhaseMap( 16, 1, 4 );    // default: void inside of the ring
        tPhaseMap( 9 )  = 3;                       // inner shell
        tPhaseMap( 13 ) = 2;                       // outer shell
        tPhaseMap( 14 ) = 1;                       // block
        tPhaseMap( 15 ) = 0;                       // void between the ring and the block

        aParameterLists.set( "number_of_phases", 5 );
        aParameterLists.set( "phase_table", moris::ios::stringify( tPhaseMap ) );
        aParameterLists.set( "print_phase_table", false );

        /* ------------------------------------------- Ring ------------------------------------------- */

        // inner surface, interface of the shells and outer surface
        for ( uint iShell : { 2, 1, 0 } )
        {
            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
            aParameterLists.set( "center_x", 0.0 );
            aParameterLists.set( "center_y", tRingCenterY );
            aParameterLists.set( "radius", tRingOuterRadius - iShell * tRingShellThickness );
            aParameterLists.set( "number_of_refinements", 0 );
            aParameterLists.set( "refinement_mesh_index", 0 );
        }

        /* ------------------------------------------- Block ------------------------------------------ */
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
        aParameterLists.set( "center_x", 0.0 );
        aParameterLists.set( "center_y", 0.0 );
        aParameterLists.set( "normal_x", 0.0 );
        aParameterLists.set( "normal_y", 1.0 );
        aParameterLists.set( "number_of_refinements", 0 );
        aParameterLists.set( "refinement_mesh_index", 0 );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### FEM ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void FEMParameterList( Module_Parameter_Lists &aParameterLists )
    {
        // All bodies use the same formulation; loop over them where possible.
        Vector< std::string > tBodies = { "TopOuter", "TopInner", "Bottom" };

        /* -------------------------------------------------------------------------------------------- */
        /*                                            Phases                                            */
        /* -------------------------------------------------------------------------------------------- */

        Vector< std::pair< std::string, std::string > > tPhases = {
            { "PhaseVoid", "0" },
            { "PhaseBottom", "1" },
            { "PhaseTopOuter", "2" },
            { "PhaseTopInner", "3" },
            { "PhaseVoidUpper", "4" }
        };

        Parameter_List pl = prm::create_phase_parameter_list();
        for ( auto const &[ tName, tIndex ] : tPhases )
        {
            pl = prm::create_phase_parameter_list();
            pl.set( "phase_name", tName );
            pl.set( "phase_indices", tIndex );
            aParameterLists( FEM::PHASES ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                           Properties                                         */
        /* -------------------------------------------------------------------------------------------- */

        /* -------------------------------------- Young's Modulus ------------------------------------- */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropYoungsTopInner" );
        pl.set( "function_parameters", std::to_string( tEmodTopInner ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropYoungsTopOuter" );
        pl.set( "function_parameters", std::to_string( tEmodTopOuter ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropYoungsBottom" );
        pl.set( "function_parameters", std::to_string( tEmodBottom ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* --------------------------------------- Poisson's Ratio ------------------------------------ */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropPoisson" );
        pl.set( "function_parameters", std::to_string( tPoisson ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* ---------------------------------- Prescribed Displacements -------------------------------- */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropDirichletTop" );
        pl.set( "function_parameters", "0.0;" + std::to_string( -tVerticalDisplacement ) );
        pl.set( "value_function", F2STR( Func_Dirichlet ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropFixed" );
        pl.set( "function_parameters", "0.0;0.0" );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                      Constitutive Models                                     */
        /* -------------------------------------------------------------------------------------------- */

        // compressible Neo-Hookean material in plane strain
        for ( auto const &tBody : tBodies )
        {
            pl = prm::create_constitutive_model_parameter_list();
            pl.set( "constitutive_name", "Material" + tBody );
            pl.set( "phase_name", "Phase" + tBody );
            pl.set( "constitutive_type", (uint)fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS );
            pl.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
            pl.set( "properties", "PropYoungs" + tBody + ",YoungsModulus;PropPoisson,PoissonRatio" );
            pl.set( "model_type", fem::Model_Type::PLANE_STRAIN );
            aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                    Stabilization Parameters                                  */
        /* -------------------------------------------------------------------------------------------- */

        for ( auto const &tBody : tBodies )
        {
            // Nitsche penalty for prescribed displacements
            pl = prm::create_stabilization_parameter_parameter_list();
            pl.set( "stabilization_name", "SPDirichletNitsche" + tBody );
            pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
            pl.set( "function_parameters", "100.0" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            pl.set( "leader_properties", "PropYoungs" + tBody + ",Material" );
            aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

            // ghost penalty for cut cells
            pl = prm::create_stabilization_parameter_parameter_list();
            pl.set( "stabilization_name", "SPGPDispl" + tBody );
            pl.set( "stabilization_type", (uint)fem::Stabilization_Type::GHOST_DISPL );
            pl.set( "function_parameters", "0.05" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            pl.set( "follower_phase_name", "Phase" + tBody );
            pl.set( "leader_properties", "PropYoungs" + tBody + ",Material" );
            aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );
        }

        // Nitsche penalty for contact between the outer shell and the block
        Vector< std::string > tContactBodies = { "TopOuter", "Bottom" };
        for ( auto const &tBody : tContactBodies )
        {
            pl = prm::create_stabilization_parameter_parameter_list();
            pl.set( "stabilization_name", "SPContactInterface" + tBody );
            pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
            pl.set( "function_parameters", std::to_string( tContactStabilization ) + "/0.0" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            pl.set( "leader_properties", "PropYoungs" + tBody + ",Material" );
            aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );
        }

        // Nitsche penalty for the bond between the shells
        pl = prm::create_stabilization_parameter_parameter_list();
        pl.set( "stabilization_name", "SPShellInterface" );
        pl.set( "stabilization_type", (uint)fem::Stabilization_Type::NITSCHE_INTERFACE );
        pl.set( "function_parameters", "50.0" );
        pl.set( "leader_phase_name", "PhaseTopOuter" );
        pl.set( "follower_phase_name", "PhaseTopInner" );
        pl.set( "leader_properties", "PropYoungsTopOuter,Material" );
        pl.set( "follower_properties", "PropYoungsTopInner,Material" );
        aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                             IWGs                                             */
        /* -------------------------------------------------------------------------------------------- */

        for ( auto const &tBody : tBodies )
        {
            bool tIsBottom = tBody == "Bottom";

            // bulk
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGBulkStruct" + tBody );
            pl.set( "IWG_type", (uint)IWG_Type::STRUC_NON_LINEAR_BULK_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::BULK );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            pl.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );

            // The ends of the ring lie on the upper, the base of the block on the lower
            // domain boundary.
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGDirichlet" + tBody );
            pl.set( "IWG_type", (uint)IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            pl.set( "side_ordinals", tIsBottom ? "1" : "3" );
            pl.set( "leader_properties", tIsBottom ? "PropFixed,Dirichlet" : "PropDirichletTop,Dirichlet" );
            pl.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitsche" + tBody + ",DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );

            // ghost stabilization
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGGPDispl" + tBody );
            pl.set( "IWG_type", (uint)IWG_Type::GHOST_NORMAL_FIELD );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::DOUBLE_SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            pl.set( "follower_phase_name", "Phase" + tBody );
            pl.set( "stabilization_parameters", "SPGPDispl" + tBody + ",GhostSP" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* -------------------------------------- Shell Interface ------------------------------------- */
        pl = prm::create_IWG_parameter_list();
        pl.set( "IWG_name", "IWGShellInterface" );
        pl.set( "IWG_type", (uint)IWG_Type::STRUC_NON_LINEAR_INTERFACE_UNSYMMETRIC_NITSCHE_PF );
        pl.set( "IWG_bulk_type", (uint)fem::Element_Type::DOUBLE_SIDESET );
        pl.set( "dof_residual", "UX,UY" );
        pl.set( "leader_phase_name", "PhaseTopOuter" );
        pl.set( "follower_phase_name", "PhaseTopInner" );
        pl.set( "leader_dof_dependencies", "UX,UY" );
        pl.set( "follower_dof_dependencies", "UX,UY" );
        pl.set( "leader_constitutive_models", "MaterialTopOuter,ElastLinIso" );
        pl.set( "follower_constitutive_models", "MaterialTopInner,ElastLinIso" );
        pl.set( "stabilization_parameters", "SPShellInterface,NitscheInterface" );
        aParameterLists( FEM::IWG ).add_parameter_list( pl );

        /* ------------------------------------- Contact Interface ------------------------------------ */

        IWG_Type tContactIWGType = gHalfRingUseSeitz
                                         ? IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC
                                         : IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_UNSYMMETRIC;

        // Unbiased contact: each surface is the leader once.
        for ( auto const &tLeader : tContactBodies )
        {
            std::string tFollower = tLeader == "Bottom" ? "TopOuter" : "Bottom";

            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGContactInterface" + tLeader );
            pl.set( "IWG_type", (uint)tContactIWGType );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::NONCONFORMAL_SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "Phase" + tLeader );
            pl.set( "neighbor_phases", "PhaseVoid" );
            pl.set( "follower_phase_name", "Phase" + tFollower );
            pl.set( "leader_constitutive_models", "Material" + tLeader + ",ElastLinIso" );
            pl.set( "follower_constitutive_models", "Material" + tFollower + ",ElastLinIso" );
            pl.set( "stabilization_parameters", "SPContactInterface" + tLeader + ",NitscheInterface" );
            pl.set( "function_parameters", tContactParameters );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                             IQIs                                             */
        /* -------------------------------------------------------------------------------------------- */

        Vector< std::string > tAxes = { "X", "Y" };

        for ( auto const &tBody : tBodies )
        {
            // displacement and stress components
            for ( uint iAxis = 0; iAxis < tAxes.size(); iAxis++ )
            {
                pl = prm::create_IQI_parameter_list();
                pl.set( "IQI_name", "IQIDisp" + tBody + tAxes( iAxis ) );
                pl.set( "IQI_type", (uint)fem::IQI_Type::DOF );
                pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
                pl.set( "dof_quantity", "UX,UY" );
                pl.set( "leader_phase_name", "Phase" + tBody );
                pl.set( "vectorial_field_index", static_cast< sint >( iAxis ) );
                aParameterLists( FEM::IQI ).add_parameter_list( pl );

                pl = prm::create_IQI_parameter_list();
                pl.set( "IQI_name", "IQIStress" + tBody + tAxes( iAxis ) );
                pl.set( "IQI_type", (uint)fem::IQI_Type::NORMAL_STRESS_CAUCHY );
                pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
                pl.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );
                pl.set( "leader_phase_name", "Phase" + tBody );
                pl.set( "vectorial_field_index", static_cast< sint >( iAxis ) );
                aParameterLists( FEM::IQI ).add_parameter_list( pl );
            }

            // von Mises stress
            pl = prm::create_IQI_parameter_list();
            pl.set( "IQI_name", "IQIVonMises" + tBody );
            pl.set( "IQI_type", (uint)fem::IQI_Type::VON_MISES_STRESS_CAUCHY );
            pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
            pl.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            aParameterLists( FEM::IQI ).add_parameter_list( pl );

            // strain energy
            pl = prm::create_IQI_parameter_list();
            pl.set( "IQI_name", "IQIStrainEnergy" + tBody );
            pl.set( "IQI_type", (uint)fem::IQI_Type::STRAIN_ENERGY_NL );
            pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_constitutive_models", "Material" + tBody + ",Elast" );
            pl.set( "leader_phase_name", "Phase" + tBody );
            aParameterLists( FEM::IQI ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                          Computation                                         */
        /* -------------------------------------------------------------------------------------------- */

        aParameterLists( FEM::COMPUTATION ).set( "is_analytical_forward", true );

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

        // Newton solver with a step size that adapts to the residual; remap contact in
        // each iteration
        pl = prm::create_nonlinear_algorithm_parameter_list();
        pl.set( "NLA_Linear_solver", 0 );
        pl.set( "NLA_max_iter", tMaxIterations );
        pl.set( "NLA_rel_res_norm_drop", tRelResNormDrop );
        pl.set( "NLA_relaxation_strategy", sol::SolverRelaxationType::InvResNormAdaptive );
        pl.set( "NLA_relaxation_parameter", 1.0 );
        pl.set( "NLA_relaxation_damping", 0.5 );
        pl.set( "NLA_remap_strategy", (uint)sol::SolverRaytracingStrategy::EveryNthIteration );
        pl.set( "NLA_remap_load_step_frequency", 1 );
        pl.set( "NLA_remap_iteration_frequency", 1 );
        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list( pl );

        pl = prm::create_nonlinear_solver_parameter_list();
        pl.set( "NLA_DofTypes", "UX,UY" );
        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list( pl );

        /* ---------------------------------------- Time Solver --------------------------------------- */

        // one time step of unit length per load step
        pl = prm::create_time_solver_algorithm_parameter_list();
        pl.set( "TSA_Num_Time_Steps", gHalfRingNumLoadSteps );
        pl.set( "TSA_Time_Frame", static_cast< real >( gHalfRingNumLoadSteps ) );
        pl.set( "TSA_Nonlinear_Solver", 0 );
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
        aParameterLists.set( "Set_Names", tDomain );

        // Nodal displacements, average element stresses and global strain energies.
        // The result checks rely on this order.
        aParameterLists.set( "Field_Names",
                "UTopOuterX,UTopOuterY,UTopInnerX,UTopInnerY,UBottomX,UBottomY,"
                "StressTopOuterX,StressTopOuterY,StressTopInnerX,StressTopInnerY,StressBottomX,StressBottomY,"
                "VonMisesTopOuter,VonMisesTopInner,VonMisesBottom,"
                "StrainEnergyTopOuter,StrainEnergyTopInner,StrainEnergyBottom" );
        aParameterLists.set( "Field_Type",
                "NODAL,NODAL,NODAL,NODAL,NODAL,NODAL,"
                "ELEMENTAL_AVG,ELEMENTAL_AVG,ELEMENTAL_AVG,ELEMENTAL_AVG,ELEMENTAL_AVG,ELEMENTAL_AVG,"
                "ELEMENTAL_AVG,ELEMENTAL_AVG,ELEMENTAL_AVG,"
                "GLOBAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names",
                "IQIDispTopOuterX,IQIDispTopOuterY,IQIDispTopInnerX,IQIDispTopInnerY,IQIDispBottomX,IQIDispBottomY,"
                "IQIStressTopOuterX,IQIStressTopOuterY,IQIStressTopInnerX,IQIStressTopInnerY,IQIStressBottomX,IQIStressBottomY,"
                "IQIVonMisesTopOuter,IQIVonMisesTopInner,IQIVonMisesBottom,"
                "IQIStrainEnergyTopOuter,IQIStrainEnergyTopInner,IQIStrainEnergyBottom" );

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
