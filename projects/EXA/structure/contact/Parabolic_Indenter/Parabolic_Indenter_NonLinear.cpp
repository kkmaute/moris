/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * linear_contact_phasebased.cpp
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
#include <string>

//---------------------------------------------------------------

#define F2STR( func ) #func

using moris::fem::IWG_Type;

//---------------------------------------------------------------

// The EXA driver configures each case before loading this library. Standalone
// inputs retain the original frictionless Mlika configuration by default.
#ifdef MORIS_INDENTER_TEST_DRIVER
extern uint        gInterpolationOrder;
extern uint        gCaseIndex;
extern bool        gIndenterUseSeitz;
extern bool        gIndenterSensitivity;
extern moris::real gIndenterFrictionCoefficient;
extern moris::real gIndenterTangentialDisplacement;
extern moris::uint gIndenterTimeSteps;
#else
uint        gInterpolationOrder             = 1;
uint        gCaseIndex                      = 1;
bool        gIndenterUseSeitz               = false;
bool        gIndenterSensitivity            = false;
moris::real gIndenterFrictionCoefficient    = -1.0;
moris::real gIndenterTangentialDisplacement = 0.0;
moris::uint gIndenterTimeSteps              = 1;
#endif

#ifndef MORIS_INDENTER_INPUT_LIBRARY
#define MORIS_INDENTER_INPUT_LIBRARY "./Parabolic_Indenter_NonLinear.so"
#endif

//---------------------------------------------------------------

#ifdef __cplusplus
extern "C" {
#endif
namespace moris
{
    /* -------------------------------------- Geometry Setting -------------------------------------- */
    real tHeight = 1.0;
    real tWidth  = 1.0;

    uint tNumElems  = 10;
    uint tNumElemsX = tNumElems;
    uint tNumElemsY = tNumElems;

    real tInitialGap           = 0.001;
    real tInitialGapMiddle     = 0.503 * tHeight;
    real tPenetration          = 0.05;
    real tVerticalDisplacement = -tInitialGap - tPenetration;

    /* --------------------------------------- Top Geometry ----------------------------------------- */
    bool tTopIsPlane         = false;
    bool tTopHasSymmetryWest = false;
    bool tTopHasSymmetryEast = false;

    real tInterfaceTopAngle = 0 * M_PI / 180.0;
    real tTopYShift         = tInitialGapMiddle + tInitialGap / 2;
    real tTopXShift         = 0.5;
    real tTopParabolaFactor = 1;

    /* --------------------------------------- Bottom Geometry -------------------------------------- */
    bool tBottomIsPlane         = true;
    bool tBottomHasSymmetryWest = false;
    bool tBottomHasSymmetryEast = false;

    real tInterfaceBottomAngle = 0 * M_PI / 180.0;
    real tBottomYShift         = tInitialGapMiddle - tInitialGap / 2;
    real tBottomXShift         = 0.5;
    real tBottomParabolaFactor = -0.7;

    /* ------------------------------------- Material Parameters ------------------------------------ */
    real tTopEmod    = 1000.0;
    real tBottomEmod = 1000.0;
    real tTopPois    = 0.0;
    real tBottomPois = 0.0;

    /* --------------------------------------- Domain Setting --------------------------------------- */
    std::string tInterpolationOrder     = std::to_string( gInterpolationOrder );
    std::string tDomainTop              = "HMR_dummy_n_p1,HMR_dummy_c_p1";
    std::string tDomainBottom           = "HMR_dummy_n_p2,HMR_dummy_c_p2";
    std::string tContactInterfaceTop    = "ncss|iside_b0_1_b1_0|iside_b0_2_b1_0";
    std::string tContactInterfaceBottom = "ncss|iside_b0_2_b1_0|iside_b0_1_b1_0";
    std::string tContactInterface       = tContactInterfaceBottom + "," + tContactInterfaceTop;
    std::string tDomain                 = tDomainTop + "," + tDomainBottom;

    /* ------------------------------------------ File I/O ------------------------------------------ */
    std::string tOutputFileName =
            "Parabolic_Indenter_NonLinear_Case_" + std::to_string( gCaseIndex )
            + ( gIndenterUseSeitz ? ".exo" : "" );

    /* ------------------------------------------- Solver ------------------------------------------- */
    int tMaxIterations = 200;

    real tRelResNormDrop = gIndenterUseSeitz ? 1e-11 : 1e-8;
    real tRelaxation     = 1.0;

    int  tLoadControlSteps    = 15;
    real tLoadControlFactor   = 0.1;
    real tLoadControlRelRes   = 1e-2;
    real tLoadControlExponent = 1.0;

    real tRemapResidualChange     = -1e-2;
    int  tRemapLoadStepFrequency  = 1;
    int  tRemapIterationFrequency = 10;
    auto tRaytracingStrategy      = sol::SolverRaytracingStrategy::MixedNthLoadStepAndResidualChange;
    real tMaxNegativeRayLength    = -0.005;
    real tMaxPositiveRayLength    = 0.01;

    mtk::Integration_Order tNonconformalIntegrationOrder = mtk::Integration_Order::BAR_6;

    /* ------------------------------------------- Contact ------------------------------------------ */
    std::string tContactType          = gIndenterUseSeitz ? "seitz" : "mlika";
    std::string tContactBias          = "unsymmetric";
    std::string tContactStabilization = "10.0";

    std::string tFrictionCoefficient = std::to_string( gIndenterFrictionCoefficient );
    std::string tPenaltyOnly         = "0";
    std::string tDebugFlag           = "0";
    std::string tFrictionGamma       = "0";

    /* -------------------------------------- Control Variables ------------------------------------- */
    bool tOnlyGenerateMesh   = false;
    bool tUseGhost           = true;
    bool tTopHasDirichlet    = true;
    bool tBottomHasDirichlet = true;

    /* ---------------------------------------------------------------------------------------------- */
    /*                                         Field Functions                                        */
    /* ---------------------------------------------------------------------------------------------- */

    /* --------------------------------------- Phase Indexing --------------------------------------- */
    uint Phase_Index_Split( const Bitset< 2 > &aGeometrySigns )
    {
        if ( aGeometrySigns.test( 1 ) )
        {
            if ( aGeometrySigns.test( 0 ) )
            {
                return 1;    // upper domain
            }
            return 0;    // interface
        }
        return 2;    // bottom
    }

    /* ----------------------------------- Geometry Field Function ---------------------------------- */

    real tMinimumLevelSetValue = 1.0e-8;

    // Level set function for a parabola that splits the domain into a top and a bottom part.
    real Parabola( const Matrix< DDRMat > &aCoordinates,
            const Vector< real >          &aGeometryParameters )
    {

        real tXShift = aGeometryParameters( 0 );
        real tYShift = aGeometryParameters( 1 );
        real tFactor = aGeometryParameters( 2 );

        real x = aCoordinates( 0 ) - tXShift;
        real y = aCoordinates( 1 ) - tYShift;

        // Compute Signed-Distance field
        real tVal = y - ( tFactor * x * x );

        return ( std::abs( tVal ) < tMinimumLevelSetValue ) ? tMinimumLevelSetValue : tVal;
    }

    /* ----------------------------------- Property Field Function ---------------------------------- */

    void Func_Const( Matrix< DDRMat >       &aPropMatrix,
            Vector< Matrix< DDRMat > >      &aParameters,
            fem::Field_Interpolator_Manager *aFIManager )
    {
        aPropMatrix = aParameters( 0 );
    }

    void Func_Dirichlet( Matrix< DDRMat >   &aPropMatrix,
            Vector< Matrix< DDRMat > >      &aParameters,
            fem::Field_Interpolator_Manager *aFIManager )
    {
        real tLoadFactor = gLogger.get_action_data( "NonLinearAlgorithm", "Newton", "Solve", "LoadFactor" );
        // Residual partials are also evaluated outside the Newton trace. The
        // logger returns its sentinel there; use the converged physical load.
        if ( tLoadFactor == MORIS_REAL_MAX )
        {
            tLoadFactor = 1.0;
        }
        // The legacy case applies one load. Seitz cases ramp the prescribed
        // motion over physical steps so previous displacements enter the slip increment.
        const real tTimeFactor = gIndenterUseSeitz
                                       ? aFIManager->get_IP_geometry_interpolator()->get_time_coeff()( 1 ) / 10.0
                                       : 1.0;
        aPropMatrix            = aParameters( 0 ) * ( tLoadFactor * tTimeFactor );
    }

    void Func_Youngs_Design( Matrix< DDRMat > &aValue,
            Vector< Matrix< DDRMat > > &,
            fem::Field_Interpolator_Manager *aManager )
    {
        aValue = aManager->get_field_interpolators_for_type( gen::PDV_Type::ELASTIC_MODULUS )->val();
    }

    void Func_Youngs_Design_Derivative( Matrix< DDRMat > &aValue,
            Vector< Matrix< DDRMat > > &,
            fem::Field_Interpolator_Manager *aManager )
    {
        aValue = aManager->get_field_interpolators_for_type( gen::PDV_Type::ELASTIC_MODULUS )->N();
    }

    void Func_Linear_Along_X( Matrix< DDRMat > &aPropMatrix,
            Vector< Matrix< DDRMat > >         &aParameters,
            fem::Field_Interpolator_Manager    *aFIManager )
    {

        real tLoadFactor = gLogger.get_action_data( "NonLinearAlgorithm", "Newton", "Solve", "LoadFactor" );
        auto tXp         = aFIManager->get_IP_geometry_interpolator()->valx();
        auto a           = aParameters( 0 )( 0 );
        auto b           = aParameters( 0 )( 1 );

        aPropMatrix = {
            { 0.0 },
            { a * tXp( 0 ) + b },
        };
        aPropMatrix = aPropMatrix * tLoadFactor;
    }

    void Func_Select_X( Matrix< DDRMat >    &aPropMatrix,
            Vector< Matrix< DDRMat > >      &aParameters,
            fem::Field_Interpolator_Manager *aFIManager )
    {
        aPropMatrix.set_size( 2, 2, 0.0 );
        aPropMatrix( 0, 0 ) = 1.0;
    }

    bool Output_Criterion( tsa::Time_Solver *aTimeSolver ) { return true; }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### OPT ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void OPTParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", gIndenterSensitivity );
        if ( gIndenterSensitivity )
        {
            aParameterLists.set( "problem", "user_defined" );
            aParameterLists.set( "library", MORIS_INDENTER_INPUT_LIBRARY );
            aParameterLists( OPT::ALGORITHMS ).add_parameter_list( opt::Optimization_Algorithm_Type::SWEEP );
            aParameterLists.set( "hdf5_path", "Seitz_Indenter_Sensitivity.hdf5" );
            aParameterLists.set( "num_evaluations_per_adv", "1" );
            aParameterLists.set( "include_bounds", false );
            aParameterLists.set( "finite_difference_type", "all" );
            aParameterLists.set( "finite_difference_epsilons", "1e-3,5e-4" );
        }
    }

    Matrix< DDSMat > get_constraint_types() { return { { 1 } }; }
    Matrix< DDRMat > compute_objectives( const Vector< real > &, const Vector< real > &aCriteria ) { return { { aCriteria( 0 ) } }; }
    Matrix< DDRMat > compute_constraints( const Vector< real > &, const Vector< real > &aCriteria ) { return { { aCriteria( 1 ) } }; }
    Matrix< DDRMat > compute_dobjective_dadv( const Vector< real > &aADVs, const Vector< real > & ) { return Matrix< DDRMat >( 1, aADVs.size(), 0.0 ); }
    Matrix< DDRMat > compute_dconstraint_dadv( const Vector< real > &aADVs, const Vector< real > & ) { return Matrix< DDRMat >( 1, aADVs.size(), 0.0 ); }
    Matrix< DDRMat > compute_dobjective_dcriteria( const Vector< real > &, const Vector< real > & ) { return { { 1.0, 0.0 } }; }
    Matrix< DDRMat > compute_dconstraint_dcriteria( const Vector< real > &, const Vector< real > & ) { return { { 0.0, 1.0 } }; }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### HMR ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void HMRParameterList( Module_Parameter_Lists &aParameterLists )
    {
        /* --------------------------------------- Domain Settings ------------------------------------ */
        aParameterLists.set( "number_of_elements_per_dimension", tNumElemsX, tNumElemsY );
        aParameterLists.set( "domain_dimensions", tWidth, tHeight );

        /* ---------------------------------------- Lagrange Mesh ------------------------------------- */
        aParameterLists.set( "lagrange_pattern", "0" );
        aParameterLists.set( "lagrange_orders", tInterpolationOrder );
        aParameterLists.set( "lagrange_output_meshes", "0" );

        /* -------------------------------------- B-Spline Mesh --------------------------------------- */
        aParameterLists.set( "bspline_pattern", "0" );
        aParameterLists.set( "bspline_orders", tInterpolationOrder );
        aParameterLists.set( "lagrange_to_bspline", "0" );

        /* ----------------------------------------- Refinement --------------------------------------- */
        aParameterLists.set( "refinement_buffer", 0 );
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
        aParameterLists.set( "ghost_stab", tUseGhost );
        aParameterLists.set( "multigrid", false );
        aParameterLists.set( "verbose", true );
        aParameterLists.set( "print_enriched_ig_mesh", true );
        aParameterLists.set( "exodus_output_XTK_ig_mesh", true );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
        aParameterLists.set( "only_generate_xtk_temp", tOnlyGenerateMesh );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### GEN ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void GENParameterList( Module_Parameter_Lists &aParameterLists )
    {
        if ( gIndenterUseSeitz )
        {
            aParameterLists.set( "IQI_types", "IQITopYIntegral", "IQITopXIntegral" );
        }
        if ( gIndenterSensitivity )
        {
            // One material ADV on the top body; the bottom modulus is fixed.
            aParameterLists.set( "PDV_types", "ELASTIC_MODULUS" );
            aParameterLists( GEN::PROPERTIES ).add_parameter_list( gen::Field_Type::CONSTANT );
            aParameterLists.set( "name", "TopYoungsModulus" );
            aParameterLists.set( "constant", 900.0, tTopEmod, 1100.0 );
            aParameterLists.set( "pdv_type", "ELASTIC_MODULUS" );
            aParameterLists.set( "pdv_mesh_set_names", "HMR_dummy_n_p1", "HMR_dummy_c_p1" );
            aParameterLists( GEN::GENERAL );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                        GEN Parameter                                         */
        /* -------------------------------------------------------------------------------------------- */
        aParameterLists.set( "number_of_phases", 3 );
        aParameterLists.set( "phase_function_name", F2STR( Phase_Index_Split ) );
        /* -------------------------------------------------------------------------------------------- */
        /*                                      Geometry Parameter                                      */
        /* -------------------------------------------------------------------------------------------- */

        /* ----------------------------------------- Top Plane ---------------------------------------- */
        if ( tTopIsPlane )
        {
            // calculate the components of the rotated normal
            real tNormalX = std::cos( tInterfaceTopAngle + M_PI_2 );
            real tNormalY = std::sin( tInterfaceTopAngle + M_PI_2 );

            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
            aParameterLists.set( "center_x", tTopXShift );
            aParameterLists.set( "center_y", tTopYShift );
            aParameterLists.set( "normal_x", tNormalX );
            aParameterLists.set( "normal_y", tNormalY );
            aParameterLists.set( "number_of_refinements", 0 );
            aParameterLists.set( "refinement_mesh_index", 0 );
        }
        else
        {
            // use a parabola for the top side
            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
            aParameterLists.set( "field_function_name", "Parabola" );
            aParameterLists.insert( "variable_1", tTopXShift );
            aParameterLists.insert( "variable_2", tTopYShift );
            aParameterLists.insert( "variable_3", tTopParabolaFactor );
        }

        /* --------------------------------------- Bottom Plane --------------------------------------- */
        if ( tBottomIsPlane )
        {
            // calculate the components of the rotated normal
            real tNormalX = std::cos( tInterfaceBottomAngle + M_PI_2 );
            real tNormalY = std::sin( tInterfaceBottomAngle + M_PI_2 );

            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
            aParameterLists.set( "center_x", tBottomXShift );
            aParameterLists.set( "center_y", tBottomYShift );
            aParameterLists.set( "normal_x", tNormalX );
            aParameterLists.set( "normal_y", tNormalY );

            aParameterLists.set( "number_of_refinements", 0 );
            aParameterLists.set( "refinement_mesh_index", 0 );
        }
        else
        {
            // use a parabola for the bottom side
            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
            aParameterLists.set( "field_function_name", "Parabola" );
            aParameterLists.insert( "variable_1", tBottomXShift );
            aParameterLists.insert( "variable_2", tBottomYShift );
            aParameterLists.insert( "variable_3", tBottomParabolaFactor );
        }
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### FEM ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void FEMParameterList( Module_Parameter_Lists &aParameterLists )
    {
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

        pl = prm::create_phase_parameter_list();
        pl.set( "phase_name", "PhaseAll" );
        pl.set( "phase_indices", "1,2" );
        aParameterLists( FEM::PHASES ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                           Properties                                         */
        /* -------------------------------------------------------------------------------------------- */

        /* -------------------------------------- Youngs Modulus -------------------------------------- */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropYoungsTop" );
        pl.set( "function_parameters", std::to_string( tTopEmod ) );
        pl.set( "value_function", gIndenterSensitivity ? "Func_Youngs_Design" : F2STR( Func_Const ) );
        if ( gIndenterSensitivity )
        {
            pl.set( "dv_dependencies", "ELASTIC_MODULUS" );
            pl.set( "dv_derivative_functions", "Func_Youngs_Design_Derivative" );
        }
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropYoungsBottom" );
        pl.set( "function_parameters", std::to_string( tBottomEmod ) );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* ------------------------------------------ Poisson ----------------------------------------- */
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

        /* --------------------------------------- Dirichlet Top -------------------------------------- */
        if ( tTopHasDirichlet )
        {
            pl = prm::create_property_parameter_list();
            pl.set( "property_name", "PropDirichletTop" );
            pl.set( "function_parameters", std::to_string( gIndenterTangentialDisplacement ) + ";" + std::to_string( tVerticalDisplacement ) );
            pl.set( "value_function", F2STR( Func_Dirichlet ) );
            aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );
        }

        /* ------------------------------------- Dirichlet Bottom ------------------------------------- */
        if ( tBottomHasDirichlet )
        {
            pl = prm::create_property_parameter_list();
            pl.set( "property_name", "PropDirichletBottom" );
            pl.set( "function_parameters", "0.0;0.0" );
            pl.set( "value_function", F2STR( Func_Const ) );
            aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );
        }

        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropFixed" );
        pl.set( "function_parameters", "0.0;0.0" );
        pl.set( "value_function", F2STR( Func_Const ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* -------------------------------------- Symmetry Plane -------------------------------------- */
        pl = prm::create_property_parameter_list();
        pl.set( "property_name", "PropSelectX" );
        pl.set( "function_parameters", "0.0;0.0" );
        pl.set( "value_function", F2STR( Func_Select_X ) );
        aParameterLists( FEM::PROPERTIES ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                       Constitutive Model                                     */
        /* -------------------------------------------------------------------------------------------- */

        /* ----------------------------------- Elastic Material Top ----------------------------------- */
        pl = prm::create_constitutive_model_parameter_list();
        pl.set( "constitutive_name", "MaterialTop" );
        pl.set( "phase_name", "PhaseTop" );
        pl.set( "constitutive_type",
                (uint)fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS );
        pl.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
        pl.set( "properties",
                "PropYoungsTop,YoungsModulus;"
                "PropPoissonTop,PoissonRatio" );
        pl.set( "model_type", fem::Model_Type::PLANE_STRAIN );
        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list( pl );

        /* -------------------------------- Elastic Material Bottom ----------------------------------- */
        pl = prm::create_constitutive_model_parameter_list();
        pl.set( "constitutive_name", "MaterialBottom" );
        pl.set( "phase_name", "PhaseBottom" );
        pl.set( "constitutive_type",
                (uint)fem::Constitutive_Type::STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_WRIGGERS );
        pl.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
        pl.set( "properties",
                "PropYoungsBottom,YoungsModulus;"
                "PropPoissonBottom,PoissonRatio" );
        pl.set( "model_type", fem::Model_Type::PLANE_STRAIN );
        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                     Stabilization Parameter                                  */
        /* -------------------------------------------------------------------------------------------- */

        pl = prm::create_stabilization_parameter_parameter_list();
        pl.set( "stabilization_name", "SPDirichletNitscheTop" );
        pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
        pl.set( "function_parameters", "100.0" );
        pl.set( "leader_phase_name", "PhaseTop" );
        pl.set( "leader_properties", "PropYoungsTop,Material" );
        aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

        pl = prm::create_stabilization_parameter_parameter_list();
        pl.set( "stabilization_name", "SPDirichletNitscheBottom" );
        pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
        pl.set( "function_parameters", "100.0" );
        pl.set( "leader_phase_name", "PhaseBottom" );
        pl.set( "leader_properties", "PropYoungsBottom,Material" );
        aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

        pl = prm::create_stabilization_parameter_parameter_list();
        pl.set( "stabilization_name", "SPContactInterfaceTop" );
        pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
        pl.set( "function_parameters", tContactStabilization );
        pl.set( "leader_phase_name", "PhaseTop" );
        pl.set( "leader_properties", "PropYoungsTop,Material" );
        aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

        pl = prm::create_stabilization_parameter_parameter_list();
        pl.set( "stabilization_name", "SPContactInterfaceBottom" );
        pl.set( "stabilization_type", (uint)fem::Stabilization_Type::DIRICHLET_NITSCHE );
        pl.set( "function_parameters", tContactStabilization );
        pl.set( "leader_phase_name", "PhaseBottom" );
        pl.set( "leader_properties", "PropYoungsBottom,Material" );
        aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

        // create ghost penalty displacement Top
        pl = prm::create_stabilization_parameter_parameter_list();
        pl.set( "stabilization_name", "SPGPDisplTop" );
        pl.set( "stabilization_type", (uint)fem::Stabilization_Type::GHOST_DISPL );
        pl.set( "function_parameters", "0.05" );
        pl.set( "leader_phase_name", "PhaseTop" );
        pl.set( "follower_phase_name", "PhaseTop" );
        pl.set( "leader_properties", "PropYoungsTop,Material" );
        aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

        // create ghost penalty  displacement Bottom
        pl = prm::create_stabilization_parameter_parameter_list();
        pl.set( "stabilization_name", "SPGPDisplBottom" );
        pl.set( "stabilization_type", (uint)fem::Stabilization_Type::GHOST_DISPL );
        pl.set( "function_parameters", "0.05" );
        pl.set( "leader_phase_name", "PhaseBottom" );
        pl.set( "follower_phase_name", "PhaseBottom" );
        pl.set( "leader_properties", "PropYoungsBottom,Material" );
        aParameterLists( FEM::STABILIZATION ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                               IWG                                            */
        /* -------------------------------------------------------------------------------------------- */

        /* -------------------------------------- Body Material Top ----------------------------------- */
        pl = prm::create_IWG_parameter_list();
        pl.set( "IWG_name", "IWGBulkStructTop" );
        pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_BULK_PF );
        pl.set( "IWG_bulk_type", (uint)fem::Element_Type::BULK );
        pl.set( "dof_residual", "UX,UY" );
        pl.set( "leader_phase_name", "PhaseTop" );
        pl.set( "leader_dof_dependencies", "UX,UY" );
        pl.set( "leader_constitutive_models", "MaterialTop,ElastLinIso" );
        aParameterLists( FEM::IWG ).add_parameter_list( pl );

        /* ----------------------------- Body Material Bottom (Left or Whole) ------------------------- */
        pl = prm::create_IWG_parameter_list();
        pl.set( "IWG_name", "IWGBulkStructBottom" );
        pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_BULK_PF );
        pl.set( "IWG_bulk_type", (uint)fem::Element_Type::BULK );
        pl.set( "dof_residual", "UX,UY" );
        pl.set( "leader_phase_name", "PhaseBottom" );
        pl.set( "leader_dof_dependencies", "UX,UY" );
        pl.set( "leader_constitutive_models", "MaterialBottom,ElastLinIso" );
        aParameterLists( FEM::IWG ).add_parameter_list( pl );

        /* ---------------------------------------- Dirichlet Top ------------------------------------- */
        if ( tTopHasDirichlet )
        {
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGDirichletTop" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseTop" );
            pl.set( "side_ordinals", "3" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_properties", "PropDirichletTop,Dirichlet" );
            pl.set( "leader_constitutive_models", "MaterialTop,ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitscheTop,DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* -------------------------------------- Dirichlet Bottom ------------------------------------ */
        if ( tBottomHasDirichlet )
        {
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGDirichletBottom" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseBottom" );
            pl.set( "side_ordinals", "1" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_properties", "PropDirichletBottom,Dirichlet" );
            pl.set( "leader_constitutive_models", "MaterialBottom,ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitscheBottom,DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* ---------------------------------------- Symmetry ------------------------------------------ */
        if ( tTopHasSymmetryWest )
        {
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGSymmetryTopWest" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseTop" );
            pl.set( "side_ordinals", "4" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_properties", "PropFixed,Dirichlet;PropSelectX,Select" );
            pl.set( "leader_constitutive_models", "MaterialTop,ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitscheTop,DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        if ( tTopHasSymmetryEast )
        {
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGSymmetryTopEast" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseTop" );
            pl.set( "side_ordinals", "2" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_properties", "PropFixed,Dirichlet;PropSelectX,Select" );
            pl.set( "leader_constitutive_models", "MaterialTop,ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitscheTop,DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        if ( tBottomHasSymmetryWest )
        {
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGSymmetryBottomWest" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseBottom" );
            pl.set( "side_ordinals", "4" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_properties", "PropFixed,Dirichlet;PropSelectX,Select" );
            pl.set( "leader_constitutive_models", "MaterialBottom,ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitscheBottom,DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        if ( tBottomHasSymmetryEast )
        {
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGSymmetryBottomEast" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseBottom" );
            pl.set( "side_ordinals", "2" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_properties", "PropFixed,Dirichlet;PropSelectX,Select" );
            pl.set( "leader_constitutive_models", "MaterialBottom,ElastLinIso" );
            pl.set( "stabilization_parameters", "SPDirichletNitscheBottom,DirichletNitsche" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* ------------------------------------- Contact Interface ------------------------------------ */
        // determine the requested contact type
        IWG_Type tContactIWGType = IWG_Type::END_IWG_TYPE;
        if ( tContactType == "mlika" )
        {
            if ( tContactBias == "symmetric" )
            {
                tContactIWGType = IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_SYMMETRIC;
            }

            if ( tContactBias == "unsymmetric" )
            {
                tContactIWGType = IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_UNSYMMETRIC;
            }

            if ( tContactBias == "neutral" )
            {
                tContactIWGType = IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL;
            }
        }

        if ( tContactType == "seitz" )
        {
            if ( tContactBias == "symmetric" )
            {
                tContactIWGType = IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_SYMMETRIC;
            }

            if ( tContactBias == "unsymmetric" )
            {
                tContactIWGType = IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_UNSYMMETRIC;
            }

            if ( tContactBias == "neutral" )
            {
                tContactIWGType = IWG_Type::STRUC_NONLINEAR_CONTACT_SEITZ_UNBIASED_NEUTRAL;
            }
        }

        if ( tContactType == "small" )
        {
            if ( tContactBias == "symmetric" )
            {
                tContactIWGType = IWG_Type::STRUC_LINEAR_CONTACT_NORMAL_SYMMETRIC_NITSCHE_UNBIASED;
            }

            if ( tContactBias == "unsymmetric" )
            {
                tContactIWGType = IWG_Type::STRUC_LINEAR_CONTACT_NORMAL_UNSYMMETRIC_NITSCHE_UNBIASED;
            }

            if ( tContactBias == "neutral" )
            {
                tContactIWGType = IWG_Type::STRUC_LINEAR_CONTACT_NORMAL_NEUTRAL_NITSCHE_UNBIASED;
            }
        }

        pl = prm::create_IWG_parameter_list();
        pl.set( "IWG_name", "IWGContactInterfaceTop" );
        pl.set( "IWG_type", (uint)tContactIWGType );
        pl.set( "IWG_bulk_type", (uint)fem::Element_Type::NONCONFORMAL_SIDESET );
        pl.set( "dof_residual", "UX,UY" );
        pl.set( "leader_phase_name", "PhaseTop" );
        pl.set( "neighbor_phases", "PhaseVoid" );
        pl.set( "follower_phase_name", "PhaseBottom" );
        pl.set( "leader_dof_dependencies", "UX,UY" );
        pl.set( "follower_dof_dependencies", "UX,UY" );
        pl.set( "leader_constitutive_models", "MaterialTop,ElastLinIso" );
        pl.set( "follower_constitutive_models", "MaterialBottom,ElastLinIso" );
        pl.set( "stabilization_parameters", "SPContactInterfaceTop,NitscheInterface" );
        pl.set( "analytical_jacobian", true );
        pl.set( "function_parameters", tFrictionCoefficient + "/" + tFrictionGamma + "/" + tPenaltyOnly + "/" + tDebugFlag );
        aParameterLists( FEM::IWG ).add_parameter_list( pl );

        pl = prm::create_IWG_parameter_list();
        pl.set( "IWG_name", "IWGContactInterfaceBottom" );
        pl.set( "IWG_type", (uint)tContactIWGType );
        pl.set( "IWG_bulk_type", (uint)fem::Element_Type::NONCONFORMAL_SIDESET );
        pl.set( "dof_residual", "UX,UY" );
        pl.set( "leader_phase_name", "PhaseBottom" );
        pl.set( "neighbor_phases", "PhaseVoid" );
        pl.set( "follower_phase_name", "PhaseTop" );
        pl.set( "leader_dof_dependencies", "UX,UY" );
        pl.set( "follower_dof_dependencies", "UX,UY" );
        pl.set( "leader_constitutive_models", "MaterialBottom,ElastLinIso" );
        pl.set( "follower_constitutive_models", "MaterialTop,ElastLinIso" );
        pl.set( "stabilization_parameters", "SPContactInterfaceBottom,NitscheInterface" );
        pl.set( "analytical_jacobian", true );
        pl.set( "function_parameters", tFrictionCoefficient + "/" + tFrictionGamma + "/" + tPenaltyOnly + "/" + tDebugFlag );
        aParameterLists( FEM::IWG ).add_parameter_list( pl );

        if ( tUseGhost )
        {
            // ghost  displacement
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGGPDisplTop" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::GHOST_NORMAL_FIELD );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::DOUBLE_SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseTop" );
            pl.set( "follower_phase_name", "PhaseTop" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "follower_dof_dependencies", "UX,UY" );
            pl.set( "stabilization_parameters", "SPGPDisplTop,GhostSP" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );

            // ghost  displacement
            pl = prm::create_IWG_parameter_list();
            pl.set( "IWG_name", "IWGGPDisplBottom" );
            pl.set( "IWG_type", (uint)fem::IWG_Type::GHOST_NORMAL_FIELD );
            pl.set( "IWG_bulk_type", (uint)fem::Element_Type::DOUBLE_SIDESET );
            pl.set( "dof_residual", "UX,UY" );
            pl.set( "leader_phase_name", "PhaseBottom" );
            pl.set( "follower_phase_name", "PhaseBottom" );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "follower_dof_dependencies", "UX,UY" );
            pl.set( "stabilization_parameters", "SPGPDisplBottom,GhostSP" );
            aParameterLists( FEM::IWG ).add_parameter_list( pl );
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                               IQI                                            */
        /* -------------------------------------------------------------------------------------------- */

        Vector< std::pair< std::string, std::string > > tSides      = { { "Top", "Bottom" },
                 { "Bottom", "Top" } };
        Vector< std::pair< int, std::string > >         tComponents = { { 0, "X" }, { 1, "Y" } };
        for ( auto const &[ tLeaderSide, tFollowerSide ] : tSides )
        {
            for ( auto const &[ tDir, tAxis ] : tComponents )
            {
                pl = prm::create_IQI_parameter_list();
                pl.set( "IQI_name", "IQIStress" + tLeaderSide + tAxis );
                pl.set( "IQI_type", (uint)fem::IQI_Type::NORMAL_STRESS_CAUCHY );
                pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
                pl.set( "leader_dof_dependencies", "UX,UY" );
                pl.set( "leader_constitutive_models", "Material" + tLeaderSide + ",ElastLinIso" );
                pl.set( "leader_phase_name", "Phase" + tLeaderSide );
                pl.set( "vectorial_field_index", tDir );
                aParameterLists( FEM::IQI ).add_parameter_list( pl );

                pl = prm::create_IQI_parameter_list();
                pl.set( "IQI_name", "IQIDisp" + tLeaderSide + tAxis );
                pl.set( "IQI_type", (uint)fem::IQI_Type::DOF );
                pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
                pl.set( "dof_quantity", "UX,UY" );
                pl.set( "leader_dof_dependencies", "UX,UY" );
                pl.set( "leader_phase_name", "Phase" + tLeaderSide );
                pl.set( "vectorial_field_index", tDir );
                aParameterLists( FEM::IQI ).add_parameter_list( pl );
            }

            pl = prm::create_IQI_parameter_list();
            pl.set( "IQI_name", "IQIVonMises" + tLeaderSide );
            pl.set( "IQI_type", (uint)fem::IQI_Type::VON_MISES_STRESS_CAUCHY );
            pl.set( "IQI_bulk_type", (uint)fem::Element_Type::BULK );
            pl.set( "leader_dof_dependencies", "UX,UY" );
            pl.set( "leader_constitutive_models", "Material" + tLeaderSide + ",ElastLinIso" );
            pl.set( "leader_phase_name", "Phase" + tLeaderSide );
            aParameterLists( FEM::IQI ).add_parameter_list( pl );

            /*pl = prm::create_IQI_parameter_list();
            pl.set("IQI_name", "IQIContactPressure" + tLeaderSide);
            pl.set("IQI_type", (uint)fem::IQI_Type::CONTACT_PRESSURE_CURRENT);
            pl.set("IQI_bulk_type", (uint)fem::Element_Type::NONCONFORMAL_SIDESET);
            pl.set("leader_dof_dependencies", "UX,UY");
            pl.set("leader_phase_name", "Phase" + tLeaderSide);
            pl.set("neighbor_phases", "PhaseVoid");
            pl.set("follower_phase_name", "Phase" + tFollowerSide);
            pl.set("leader_constitutive_models", "Material" + tLeaderSide + ",TractionCM");
            aParameterLists( FEM::IQI ).add_parameter_list( pl );
            */

            //    // do not use IQI gap for now (maute, 22.09.2025)
            //    //pl = prm::create_IQI_parameter_list();
            //    //pl.set( "IQI_name", "IQIGap" + tLeaderSide );
            //    //pl.set( "IQI_type", (uint)fem::IQI_Type::GAP );
            //    //pl.set( "IQI_bulk_type", (uint)fem::Element_Type::NONCONFORMAL_SIDESET );
            //    //pl.set( "leader_phase_name", "Phase" + tLeaderSide );
            //    //pl.set( "neighbor_phases", "PhaseVoid" );
            //    //pl.set( "follower_phase_name", "Phase" + tFollowerSide );
            //    //aParameterLists( FEM::IQI ).add_parameter_list( pl );
        }

        if ( gIndenterUseSeitz )
        {
            // Final-state spatial displacement integrals provide differentiable
            // objectives with sensitivity to contact and material contrast.
            for ( uint c = 0; c < 2; ++c )
            {
                pl = prm::create_IQI_parameter_list();
                pl.set( "IQI_name", c == 0 ? "IQITopXIntegral" : "IQITopYIntegral" );
                pl.set( "IQI_type", fem::IQI_Type::DOF );
                pl.set( "IQI_bulk_type", fem::Element_Type::BULK );
                pl.set( "dof_quantity", "UX,UY" );
                pl.set( "leader_dof_dependencies", "UX,UY" );
                pl.set( "leader_phase_name", "PhaseTop" );
                pl.set( "vectorial_field_index", static_cast< sint >( c ) );
                pl.set( "time_final", 10.0 );
                aParameterLists( FEM::IQI ).add_parameter_list( pl );
            }
        }

        /* -------------------------------------------------------------------------------------------- */
        /*                                   Computation Parameter List                                 */
        /* -------------------------------------------------------------------------------------------- */
        aParameterLists( FEM::COMPUTATION ).set( "is_analytical_forward", true );
        if ( gIndenterSensitivity )
        {
            // Contact state/previous-state tangents are analytical. Material
            // partials use the existing quadrature FD infrastructure.
            aParameterLists.set( "is_analytical_sensitivity", false );
            aParameterLists.set( "finite_difference_scheme", fem::FDScheme_Type::POINT_3_CENTRAL );
            aParameterLists.set( "finite_difference_perturbation_size", 1e-6 );
        }
        aParameterLists.set( "nonconformal_integration_order", static_cast< uint >( tNonconformalIntegrationOrder ) );
        aParameterLists.set( "nonconformal_max_negative_ray_length", tMaxNegativeRayLength );
        aParameterLists.set( "nonconformal_max_positive_ray_length", tMaxPositiveRayLength );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### SOL ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void SOLParameterList( Module_Parameter_Lists &aParameterLists )
    {
        /* -------------------------------------------------------------------------------------------- */
        /*                                        Linear Algorithm                                      */
        /* -------------------------------------------------------------------------------------------- */
        Parameter_List pl = prm::create_linear_algorithm_parameter_list( sol::SolverType::AMESOS_IMPL );
        pl.set( "Solver_Type", "Amesos_Umfpack" );
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                         Linear Solver                                        */
        /* -------------------------------------------------------------------------------------------- */
        pl = prm::create_linear_solver_parameter_list();
        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                      Nonlinear Algorithm                                     */
        /* -------------------------------------------------------------------------------------------- */
        pl = prm::create_nonlinear_algorithm_parameter_list();
        pl.set( "NLA_combined_res_jac_assembly", true );
        pl.set( "NLA_Linear_solver", 0 );
        pl.set( "NLA_max_iter", tMaxIterations );
        pl.set( "NLA_rel_res_norm_drop", tRelResNormDrop );
        if ( gIndenterUseSeitz )
        {
            // Resolve displacement changes from the small material FD steps.
            pl.set( "NLA_tot_res_norm", 1e-11 );
        }
        pl.set( "NLA_load_control_strategy", (uint)( sol::SolverLoadControlType::Linear ) );
        pl.set( "NLA_load_control_factor", tLoadControlFactor );
        pl.set( "NLA_load_control_steps", tLoadControlSteps );
        pl.set( "NLA_load_control_relres", tLoadControlRelRes );
        pl.set( "NLA_relaxation_parameter", tRelaxation );
        pl.set( "NLA_remap_strategy", (uint)tRaytracingStrategy );
        pl.set( "NLA_remap_load_step_frequency", tRemapLoadStepFrequency );
        pl.set( "NLA_remap_iteration_frequency", tRemapIterationFrequency );
        pl.set( "NLA_remap_residual_change_tolerance", tRemapResidualChange );
        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                       Nonlinear Solver                                       */
        /* -------------------------------------------------------------------------------------------- */
        pl = prm::create_nonlinear_solver_parameter_list();
        pl.set( "NLA_DofTypes", "UX,UY" );
        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                        Time Algorithm                                        */
        /* -------------------------------------------------------------------------------------------- */
        pl = prm::create_time_solver_algorithm_parameter_list();
        pl.set( "TSA_Num_Time_Steps", static_cast< sint >( gIndenterTimeSteps ) );
        pl.set( "TSA_Time_Frame", 10.0 );
        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                         Time Solver                                          */
        /* -------------------------------------------------------------------------------------------- */
        pl = prm::create_time_solver_parameter_list();
        pl.set( "TSA_DofTypes", "UX,UY" );
        pl.set( "TSA_Output_Indices", "0" );
        pl.set( "TSA_Output_Criteria", F2STR( Output_Criterion ) );
        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list( pl );

        /* -------------------------------------------------------------------------------------------- */
        /*                                        Solver Warehouse                                      */
        /* -------------------------------------------------------------------------------------------- */

        /* -------------------------------------------------------------------------------------------- */
        /*                                      Preconditioner List                                     */
        /* -------------------------------------------------------------------------------------------- */
        pl = moris::prm::create_preconditioner_parameter_list( sol::PreconditionerType::NONE );
        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( pl );
    }

    void MSIParameterList( Module_Parameter_Lists &aParameterLists )
    {
        /* -------------------------------------------------------------------------------------------- */
        /*                                       MSI Parameter List                                     */
        /* -------------------------------------------------------------------------------------------- */
        aParameterLists.set( "UX", 0 );
        aParameterLists.set( "UY", 0 );
    }

    /* ---------------------------------------------------------------------------------------------- */
    /*                                           ### VIS ###                                          */
    /* ---------------------------------------------------------------------------------------------- */
    void VISParameterList( Module_Parameter_Lists &aParameterLists )
    {
        /* -------------------------------------------------------------------------------------------- */
        /*                                          VIS Parameter                                       */
        /* -------------------------------------------------------------------------------------------- */
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", tOutputFileName ) );
        aParameterLists.set( "Mesh_Type", (uint)vis::VIS_Mesh_Type::STANDARD );

        std::string tSetNames = tDomain + "," + tContactInterface;

        std::string tFieldNames = "";
        std::string tFieldTypes = "";
        std::string tIQINames   = "";

        // add stress components as STRESSX, STRESSY
        Vector< std::string > tSides      = { "Top", "Bottom" };
        Vector< std::string > tComponents = { "X", "Y" };

        for ( auto const &tSide : tSides )
        {
            for ( auto const &tComponent : tComponents )
            {
                tFieldNames += ",STRESSBulk" + tSide + tComponent;
                tFieldTypes += ",ELEMENTAL_AVG";    // ELEMENTAL_AVG
                tIQINames += ",IQIStress" + tSide + tComponent;

                // add the displacement components
                tFieldNames += ",U" + tSide + tComponent;
                tFieldTypes += ",NODAL";    // ELEMENTAL_AVG
                tIQINames += ",IQIDisp" + tSide + tComponent;
            }

            tFieldNames += ",STRESSVonMises" + tSide;
            tFieldTypes += ",NODAL";    // ELEMENTAL_AVG
            tIQINames += ",IQIVonMises" + tSide;

            // add the traction components
            /*tFieldNames += ",ContactPressure" + tSide;
            tFieldTypes += ",NODAL";
            tIQINames += ",IQIContactPressure" + tSide;
            */

            // add the gap
            /*tFieldNames += ",Gap" + tSide;
            tFieldTypes += ",NODAL";
            tIQINames += ",IQIGap" + tSide;
            */
        }

        if ( gIndenterUseSeitz )
        {
            tFieldNames += ",TopYIntegral,TopXIntegral";
            tFieldTypes += ",GLOBAL,GLOBAL";
            tIQINames += ",IQITopYIntegral,IQITopXIntegral";
        }

        // remove first comma
        tFieldNames = tFieldNames.substr( 1 );
        tFieldTypes = tFieldTypes.substr( 1 );
        tIQINames   = tIQINames.substr( 1 );

        aParameterLists.set( "Set_Names", tSetNames );
        aParameterLists.set( "Field_Names", tFieldNames );
        aParameterLists.set( "Field_Type", tFieldTypes );
        aParameterLists.set( "IQI_Names", tIQINames );
        aParameterLists.set( "Save_Frequency", 1 );
        // Report physical time in the Seitz sweep even when VIS advances its
        // mesh sequence after a design update.
        aParameterLists.set( "Time_Offset", gIndenterUseSeitz ? 0.0 : 0.1 );
    }

    void MORISGENERALParameterList( Module_Parameter_Lists &aParameterLists ) {}
}    // namespace moris
#ifdef __cplusplus
}
#endif
