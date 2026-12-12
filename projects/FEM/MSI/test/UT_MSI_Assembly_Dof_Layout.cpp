/*
 * Copyright (c) 2026 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 */

#include "catch.hpp"
#include "cl_MSI_Dof_Type_Enums.hpp"
#include "cl_MSI_Equation_Set.hpp"
#include "cl_FEM_Model.hpp"
#include "cl_MSI_Model_Solver_Interface.hpp"
#include "cl_MSI_Solver_Interface.hpp"
#include "cl_MSI_Dof_Manager.hpp"
#include "cl_MSI_Pdof_Host.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_MTK_Interpolation_Rule.hpp"
#include "fn_trans.hpp"

// Exercise coefficient-map construction directly, without a mesh or solver.
#define private public
#include "cl_FEM_Set.hpp"
#undef private

#include <array>

namespace moris::MSI
{
    namespace
    {
        using Dof_Groups = Vector< Vector< Dof_Type > >;

        class Layout_Set : public fem::Set
        {
          public:
            Layout_Set( const Dof_Groups& aLeader, const Dof_Groups& aFollower )
            {
                mLeaderDofTypes   = aLeader;
                mFollowerDofTypes = aFollower;

                // All three fields exist on shared nodes, even when this set
                // contributes only temperature or only displacement.
                mUniqueDofTypeList  = { Dof_Type::UX, Dof_Type::UY, Dof_Type::TEMP };
                const uint tMapSize = static_cast< uint >( Dof_Type::END_ENUM );
                mLeaderDofTypeMap.set_size( tMapSize, 1, -1 );
                mFollowerDofTypeMap.set_size( tMapSize, 1, -1 );

                for ( uint iGroup = 0; iGroup < aLeader.size(); ++iGroup )
                {
                    mLeaderDofTypeMap( static_cast< uint >( aLeader( iGroup )( 0 ) ) ) = iGroup;
                }
                for ( uint iGroup = 0; iGroup < aFollower.size(); ++iGroup )
                {
                    mFollowerDofTypeMap( static_cast< uint >( aFollower( iGroup )( 0 ) ) ) = iGroup;
                }
            }

            void
            prepare( bool aStaggered )
            {
                this->free_matrix_memory();
                mIsStaggered = aStaggered;
                this->create_residual_dof_assembly_map();
                this->create_dof_assembly_map( aStaggered );
                this->initialize_mJacobian();
                this->initialize_mResidual();
            }

            void
            attach_interpolators( const mtk::Interpolation_Rule& aRule, fem::Geometry_Interpolator* aGeometry )
            {
                for ( uint iSide = 0; iSide < 2; ++iSide )
                {
                    const auto  tSide   = iSide == 0 ? mtk::Leader_Follower::LEADER : mtk::Leader_Follower::FOLLOWER;
                    const auto& tGroups = this->get_dof_type_list( tSide );
                    if ( tGroups.size() == 0 )
                    {
                        continue;
                    }

                    // Set owns the managers, which in turn own their FIs.
                    auto* tManager = new fem::Field_Interpolator_Manager( tGroups, this, tSide );
                    auto& tFIs     = tManager->get_dof_field_interpolators();
                    tFIs.resize( tGroups.size(), nullptr );
                    for ( uint iGroup = 0; iGroup < tGroups.size(); ++iGroup )
                    {
                        tFIs( iGroup ) = new fem::Field_Interpolator( tGroups( iGroup ).size(), aRule, aGeometry, tGroups( iGroup ) );
                    }

                    if ( iSide == 0 )
                    {
                        mLeaderFIManager = tManager;
                    }
                    else
                    {
                        mFollowerFIManager = tManager;
                    }
                }
            }
        };

        class Layout_Object : public Equation_Object
        {
            std::array< std::array< std::array< Pdof, 2 >, 3 >, 2 > mPdofs;

          public:
            Layout_Object( Layout_Set& aSet, Dof_Manager& aManager, uint aNumSides )
                    : Equation_Object( &aSet )
            {
                mNumPdofSystems = aNumSides;
                mFreePdofList.resize( aNumSides );
                mUniqueAdofTypeList.resize( aNumSides );
                const Vector< Dof_Type > tTypes = { Dof_Type::UX, Dof_Type::UY, Dof_Type::TEMP };

                for ( uint iSide = 0; iSide < aNumSides; ++iSide )
                {
                    mFreePdofList( iSide ).resize( 3 );
                    mUniqueAdofTypeList( iSide ).resize( 3 );
                    for ( uint iType = 0; iType < 3; ++iType )
                    {
                        const uint tTypeIndex = aManager.get_pdof_index_for_type( tTypes( iType ) );
                        auto&      tIds       = mUniqueAdofTypeList( iSide )( tTypeIndex );
                        const sint tFirstId   = 100 + 100 * iSide + 10 * iType;
                        tIds                  = { { tFirstId }, { tFirstId + 1 } };

                        // Nonidentity interpolation catches ordering errors that
                        // an identity projection would conceal.
                        for ( uint iNode = 0; iNode < 2; ++iNode )
                        {
                            auto& tPdof    = mPdofs[ iSide ][ iType ][ iNode ];
                            tPdof.mAdofIds = tIds;
                            tPdof.mTmatrix = iNode == 0 ? Matrix< DDRMat >( { { 1.0 }, { 0.25 } } )
                                                        : Matrix< DDRMat >( { { 0.5 }, { 2.0 } } );
                            mFreePdofList( iSide )( tTypeIndex ).push_back( &tPdof );
                        }
                    }
                }

                mFreePdofListFlag       = true;
                mUniqueAdofTypeListFlag = true;
                this->set_unique_adof_map();
            }
        };

        struct Layout_Fixture
        {
            mtk::Interpolation_Rule    mRule{ mtk::Geometry_Type::LINE, mtk::Interpolation_Type::LAGRANGE, mtk::Interpolation_Order::LINEAR, mtk::Interpolation_Type::CONSTANT, mtk::Interpolation_Order::CONSTANT };
            fem::Geometry_Interpolator mGeometry{ mRule };
            Vector< Equation_Object* > mObjects;
            Model_Solver_Interface     mMSI{ Parameter_List( "Assembly layout test" ), mObjects };
            MSI_Solver_Interface       mSolver{ &mMSI };
            fem::FEM_Model             mModel;
            Layout_Set                 mSet;

            Layout_Fixture( const Dof_Groups& aLeader, const Dof_Groups& aFollower = {} )
                    : mSet( aLeader, aFollower )
            {
                mSet.set_model_solver_interface( &mMSI );
                mSet.set_equation_model( &mModel );
                mSet.attach_interpolators( mRule, &mGeometry );
                Vector< Equation_Set* > tSets = { &mSet };
                mMSI.get_dof_manager()->initialize_pdof_type_list( tSets );
                mSolver.set_requested_dof_types( { Dof_Type::UX, Dof_Type::UY, Dof_Type::TEMP } );
            }
        };

        void
        check_matrix( const Matrix< DDRMat >& aActual, const Matrix< DDRMat >& aExpected )
        {
            REQUIRE( aActual.n_rows() == aExpected.n_rows() );
            REQUIRE( aActual.n_cols() == aExpected.n_cols() );
            for ( uint iColumn = 0; iColumn < aExpected.n_cols(); ++iColumn )
            {
                for ( uint iRow = 0; iRow < aExpected.n_rows(); ++iRow )
                {
                    CHECK( aActual( iRow, iColumn ) == Approx( aExpected( iRow, iColumn ) ).margin( 1.0e-13 ) );
                }
            }
        }
    }    // namespace

    TEST_CASE( "Assembly layout excludes unrelated shared-node fields", "[MSI][AssemblyDofLayout]" )
    {
        // A temperature-only time set shares nodes with structural elements.
        // Its matrix, projection and IDs must agree before and after FEM setup.
        Layout_Fixture   tFixture( { { Dof_Type::TEMP } } );
        Layout_Object    tObject( tFixture.mSet, *tFixture.mMSI.get_dof_manager(), 1 );
        Matrix< DDSMat > tIds;
        tObject.get_equation_obj_dof_ids( tIds );
        REQUIRE( tIds.numel() == 2 );
        CHECK( tIds( 0 ) == 120 );
        CHECK( tIds( 1 ) == 121 );

        tFixture.mSet.prepare( false );
        Matrix< DDRMat > tProjection;
        tObject.build_PADofMap_1( tProjection );
        check_matrix( tProjection, { { 1.0, 0.25 }, { 0.5, 2.0 } } );
        REQUIRE( tFixture.mSet.get_jacobian().n_rows() == 2 );
        REQUIRE( tFixture.mSet.get_residual()( 0 ).numel() == 2 );

        // Include a nonzero cross-coefficient temporal block and compare the
        // projected carry directly with an independently evaluated reference.
        Matrix< DDRMat > tB      = { { 2.0, 3.0 }, { -1.0, 4.0 } };
        Matrix< DDRMat > tLambda = { { 5.0 }, { 7.0 } };
        Matrix< DDRMat > tCarry  = trans( tProjection ) * trans( tB ) * tLambda;
        check_matrix( tCarry, { { 24.5 }, { 86.75 } } );
    }

    TEST_CASE( "Assembly layout retains field order and side-specific support", "[MSI][AssemblyDofLayout]" )
    {
        // Leader has both fields; follower has only displacement. Reversing the
        // solver's field order must also reorder FEM ranges and projected IDs.
        Layout_Fixture tFixture( { { Dof_Type::UX, Dof_Type::UY }, { Dof_Type::TEMP } },
                { { Dof_Type::UX, Dof_Type::UY } } );
        tFixture.mSolver.set_requested_dof_types( { Dof_Type::TEMP, Dof_Type::UX, Dof_Type::UY } );
        tFixture.mSet.prepare( false );
        Layout_Object tObject( tFixture.mSet, *tFixture.mMSI.get_dof_manager(), 2 );

        Matrix< DDSMat > tIds;
        tObject.get_equation_obj_dof_ids( tIds );
        Matrix< DDSMat > tExpected = { { 120 }, { 121 }, { 100 }, { 101 }, { 110 }, { 111 }, { 200 }, { 201 }, { 210 }, { 211 } };
        REQUIRE( tIds.numel() == tExpected.numel() );
        for ( uint iEntry = 0; iEntry < tExpected.numel(); ++iEntry )
        {
            CHECK( tIds( iEntry ) == tExpected( iEntry ) );
        }

        const auto& tRanges = tFixture.mSet.get_res_dof_assembly_map();
        CHECK( tRanges( 1 )( 0 ) == 0 );
        CHECK( tRanges( 0 )( 0 ) == 2 );
        CHECK( tRanges( 2 )( 0 ) == 6 );
        Matrix< DDRMat > tProjection;
        tObject.build_PADofMap_1( tProjection );
        REQUIRE( tProjection.n_rows() == 10 );
        CHECK( tFixture.mSet.get_jacobian().n_rows() == tProjection.n_rows() );
    }

    TEST_CASE( "Assembly layout refreshes subsystem requests and empty selections", "[MSI][AssemblyDofLayout]" )
    {
        // Staggered adjoint rows use requested fields and columns use secondary
        // fields. Topology/projection follow the product's secondary field space.
        Layout_Fixture tFixture( { { Dof_Type::UX, Dof_Type::UY }, { Dof_Type::TEMP } } );
        tFixture.mSolver.set_requested_dof_types( { Dof_Type::TEMP } );
        tFixture.mSolver.set_secondary_dof_types( { Dof_Type::UX, Dof_Type::UY } );
        tFixture.mSet.prepare( true );
        Layout_Object tObject( tFixture.mSet, *tFixture.mMSI.get_dof_manager(), 1 );
        CHECK( tFixture.mSet.get_jacobian().n_rows() == 2 );
        CHECK( tFixture.mSet.get_jacobian().n_cols() == 4 );
        CHECK( tFixture.mSet.get_residual()( 0 ).numel() == 4 );

        Matrix< DDSMat > tIds;
        tObject.get_equation_obj_dof_ids( tIds );
        REQUIRE( tIds.numel() == 4 );
        CHECK( tIds( 0 ) == 100 );
        CHECK( tIds( 2 ) == 110 );

        // A temperature residual can depend on previous displacement. Keep
        // this rectangular cross-field block when forming its adjoint product.
        Matrix< DDRMat > tProjection;
        tObject.build_PADofMap_1( tProjection );
        tFixture.mSet.get_jacobian() = { { 2.0, 3.0, -1.0, 4.0 }, { 1.0, -2.0, 5.0, 0.5 } };
        Matrix< DDRMat > tLambda     = { { 5.0 }, { 7.0 } };
        Matrix< DDRMat > tCarry      = trans( tProjection ) * trans( tFixture.mSet.get_jacobian() ) * tLambda;
        check_matrix( tCarry, { { 17.5 }, { 6.25 }, { 41.75 }, { 54.5 } } );

        // Changing the shared solver request must refresh the cached layout
        // even before another initialize_set() call (graph-construction path).
        tFixture.mSolver.set_secondary_dof_types( { Dof_Type::TEMP } );
        tObject.get_equation_obj_dof_ids( tIds );
        REQUIRE( tIds.numel() == 2 );
        CHECK( tIds( 0 ) == 120 );

        tFixture.mSolver.set_requested_dof_types( {} );
        tFixture.mSolver.set_secondary_dof_types( {} );
        tFixture.mSet.prepare( false );
        tObject.get_equation_obj_dof_ids( tIds );
        CHECK( tIds.numel() == 0 );
        CHECK( tFixture.mSet.get_jacobian().numel() == 0 );
        REQUIRE( tFixture.mSet.get_residual().size() == 1 );
        CHECK( tFixture.mSet.get_residual()( 0 ).numel() == 0 );
    }

    TEST_CASE( "Assembly layout expands three-dimensional vector groups", "[MSI][AssemblyDofLayout]" )
    {
        // Vector components stay together in interpolation order, while field
        // order follows the solver. No displacement is active on the follower.
        Layout_Set tSet( { { Dof_Type::UX, Dof_Type::UY, Dof_Type::UZ }, { Dof_Type::TEMP } },
                { { Dof_Type::TEMP } } );
        const auto tLayout = tSet.resolve_assembly_dof_layout( { Dof_Type::TEMP, Dof_Type::UX, Dof_Type::UY, Dof_Type::UZ } );
        REQUIRE( tLayout.mFields( 0 ).size() == 2 );
        CHECK( tLayout.mFields( 0 )( 0 ) == Dof_Type::TEMP );
        CHECK( tLayout.mFields( 0 )( 1 ) == Dof_Type::UX );
        REQUIRE( tLayout.mComponents( 0 ).size() == 4 );
        CHECK( tLayout.mComponents( 0 )( 1 ) == Dof_Type::UX );
        CHECK( tLayout.mComponents( 0 )( 2 ) == Dof_Type::UY );
        CHECK( tLayout.mComponents( 0 )( 3 ) == Dof_Type::UZ );
        REQUIRE( tLayout.mComponents( 1 ).size() == 1 );
        CHECK( tLayout.mComponents( 1 )( 0 ) == Dof_Type::TEMP );
    }

}    // namespace moris::MSI
