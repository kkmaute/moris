/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_FEM_Input.cpp
 *
 */

#include "catch.hpp"
#include "paths.hpp"
#include "cl_FEM_Model.hpp" //FEM/INT/src
#include "cl_FEM_Enums.hpp" //FEM/INT/src
#include "cl_FEM_Model_Initializer_Phasebased.hpp"
#include "fn_PRM_FEM_Parameters.hpp"
//#include "fn_Parsing_Tools.hpp" //FEM/INT/src

namespace moris::fem
{
    namespace
    {
        // Exercise initialization without constructing an integration mesh.
        class IQI_Initializer_Test : public Model_Initializer_Phasebased
        {
          public:
            explicit IQI_Initializer_Test( const Module_Parameter_Lists& aParameterLists )
                    : Model_Initializer_Phasebased( aParameterLists, nullptr, nullptr, 2, false, {} )
            {
            }

          protected:
            void create_set_info() override {}
            void print_physics_model() override {}
        };
    }    // namespace

    TEST_CASE( "Phase-based IQI dependencies retain their side", "[FEM_IQI_phase_dependencies]" )
    {
        Module_Parameter_Lists tParameterLists( Module_Type::FEM );

        for ( uint tPhaseIndex = 0; tPhaseIndex < 2; ++tPhaseIndex )
        {
            Parameter_List tPhase = prm::create_phase_parameter_list();
            tPhase.set( "phase_name", "Phase" + std::to_string( tPhaseIndex ) );
            tPhase.set( "phase_indices", std::to_string( tPhaseIndex ) );
            tParameterLists( FEM::PHASES ).add_parameter_list( tPhase );

            // Different phase fields expose accidental assignment to the leader.
            Parameter_List tIWG = prm::create_IWG_parameter_list();
            tIWG.set( "IWG_name", "Bulk" + std::to_string( tPhaseIndex ) );
            tIWG.set( "IWG_type", IWG_Type::SPATIALDIFF_BULK );
            tIWG.set( "dof_residual", tPhaseIndex == 0 ? "TEMP" : "UX,UY" );
            tIWG.set( "leader_phase_name", "Phase" + std::to_string( tPhaseIndex ) );
            tParameterLists( FEM::IWG ).add_parameter_list( tIWG );
        }

        for ( Element_Type tElementType : { Element_Type::BULK, Element_Type::DOUBLE_SIDESET, Element_Type::NONCONFORMAL_SIDESET } )
        {
            Parameter_List tIQI = prm::create_IQI_parameter_list();
            tIQI.set( "IQI_name", "Quantity" );
            tIQI.set( "IQI_type", IQI_Type::VOLUME );
            tIQI.set( "IQI_bulk_type", tElementType );
            tIQI.set( "leader_phase_name", "Phase0" );
            tIQI.set( "follower_phase_name", "Phase1" );
            tParameterLists( FEM::IQI ).add_parameter_list( tIQI );
        }

        IQI_Initializer_Test tInitializer( tParameterLists );
        tInitializer.initialize();
        const auto& tIQIs = tInitializer.get_iqis();
        REQUIRE( tIQIs.size() == 3 );
        for ( uint tIQIIndex = 0; tIQIIndex < tIQIs.size(); ++tIQIIndex )
        {
            const auto& tLeaderTypes = tIQIs( tIQIIndex )->get_dof_type_list( mtk::Leader_Follower::LEADER );
            REQUIRE( tLeaderTypes.size() == 1 );
            REQUIRE( tLeaderTypes( 0 ).size() == 1 );
            CHECK( tLeaderTypes( 0 )( 0 ) == MSI::Dof_Type::TEMP );

            const auto& tFollowerTypes = tIQIs( tIQIIndex )->get_dof_type_list( mtk::Leader_Follower::FOLLOWER );
            if ( tIQIIndex == 0 )
            {
                CHECK( tFollowerTypes.size() == 0 );
            }
            else
            {
                REQUIRE( tFollowerTypes.size() == 1 );
                REQUIRE( tFollowerTypes( 0 ).size() == 2 );
                CHECK( tFollowerTypes( 0 )( 0 ) == MSI::Dof_Type::UX );
                CHECK( tFollowerTypes( 0 )( 1 ) == MSI::Dof_Type::UY );
            }
        }
    }
}    // namespace moris::fem
