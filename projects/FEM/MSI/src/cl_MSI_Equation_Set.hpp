/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_MSI_Equation_Set.hpp
 *
 */

#ifndef SRC_FEM_CL_MSI_EQUATION_BLOCK_HPP_
#define SRC_FEM_CL_MSI_EQUATION_BLOCK_HPP_

#include "assert.h"
#include "cl_Communication_Tools.hpp"    //FEM/INT/src
#include "cl_Map.hpp"
#include "cl_MTK_Enums.hpp"
#include "cl_FEM_Enums.hpp"
#include "GEN_Data_Types.hpp"
#include "cl_MSI_Equation_Object.hpp"

#include <unordered_set>
#include <unordered_map>

namespace moris
{
    namespace mtk
    {
        class Cell;
        class Set;
    }    // namespace mtk
    namespace fem
    {
        class Field;
    }

    namespace vis
    {
        enum class Output_Type;
        enum class Field_Type;
    }    // namespace vis

    namespace MSI
    {
        class Model_Solver_Interface;
        class Design_Variable_Interface;
        class Equation_Model;
        enum class Dof_Type;

        //------------------------------------------------------------------------------
        /**
         * @brief Shared field/component ordering for FEM assembly and MSI projection.
         *
         * Each outer Vector has exactly two entries: leader at index 0 and
         * follower at index 1. An absent side has empty inner vectors. A vector
         * field such as {UX, UY} appears once as UX in mFields and as UX, UY in
         * mComponents. Fields follow solver-request order; their components
         * follow the set's interpolation-group order.
         *
         * Resolution intersects a solver request with each side's set groups.
         * Extra fields available on shared nodes are excluded. FEM uses mFields
         * to construct coefficient ranges; MSI uses mComponents to construct
         * projection blocks and algebraic assembly IDs in matching order.
         * This applies to monolithic, staggered and temporal-carry assembly.
         *
         * @see Equation_Set::resolve_assembly_dof_layout
         * @see Equation_Set::get_assembly_dof_layout
         * @see msi_assembly_dof_layout
         */
        struct Assembly_Dof_Layout
        {
            /** @brief Field-group representatives per side, used for FEM coefficient ranges. */
            Vector< Vector< Dof_Type > > mFields = Vector< Vector< Dof_Type > >( 2 );

            /** @brief Expanded scalar components per side, used for MSI projection and IDs. */
            Vector< Vector< Dof_Type > > mComponents = Vector< Vector< Dof_Type > >( 2 );
        };

        /**
         * @brief Equation set and its local assembly metadata.
         */
        class Equation_Set
        {
          private:

          protected:
            Vector< MSI::Equation_Object* > mEquationObjList;

            Vector< Matrix< DDRMat > >           mResidual;
            Matrix< DDRMat >                     mJacobian;
            Vector< Matrix< DDRMat > >           mQI;
            Vector< Matrix< DDRMat > >           mdRdp;
            Vector< Vector< Matrix< DDRMat > > > mdQIdp;

            // lists of leader and follower groups of dof types
            Vector< Vector< enum MSI::Dof_Type > > mLeaderDofTypes;
            Vector< Vector< enum MSI::Dof_Type > > mFollowerDofTypes;

            // maps for the leader and follower dof type
            moris::Matrix< DDSMat > mLeaderDofTypeMap;
            moris::Matrix< DDSMat > mFollowerDofTypeMap;

            // map of leader and follower dof types for assembly
            Vector< moris::Matrix< DDSMat > > mResDofAssemblyMap;
            Vector< moris::Matrix< DDSMat > > mJacDofAssemblyMap;

            /**
             * @brief Cached local layouts: slot 0 requested, slot 1 secondary.
             *
             * A cache slot contains separate leader/follower field and component
             * lists. Monolithic projection uses slot 0. Staggered adjoint products
             * project onto slot 1, while their Jacobian rows still use slot 0.
             */
            Vector< Assembly_Dof_Layout > mAssemblyDofLayouts = Vector< Assembly_Dof_Layout >( 2 );

            /** @brief Solver-request snapshots used to detect subsystem switches on access. */
            Vector< Vector< Dof_Type > > mAssemblyDofRequests = Vector< Vector< Dof_Type > >( 2 );

            /**
             * @brief Cache validity per request slot; zero means rebuild on access.
             *
             * Graph construction may precede initialize_set(), so resolution is
             * also available lazily. Set initialization and DOF-map reconstruction
             * invalidate both slots. Containers retain their two-entry size.
             */
            Vector< uint > mAssemblyDofLayoutValid = { 0, 0 };

            // lists of leader and follower groups of dv types
            Vector< Vector< enum gen::PDV_Type > > mLeaderDvTypes;
            Vector< Vector< enum gen::PDV_Type > > mFollowerDvTypes;

            // maps for the leader and follower dv type
            moris::Matrix< DDSMat > mLeaderDvTypeMap;
            moris::Matrix< DDSMat > mFollowerDvTypeMap;

            // lists of leader and follower groups of field types
            Vector< Vector< mtk::Field_Type > > mLeaderFieldTypes;
            Vector< Vector< mtk::Field_Type > > mFollowerFieldTypes;

            // maps for the leader and follower field type
            moris::Matrix< DDSMat > mLeaderFieldTypeMap;
            moris::Matrix< DDSMat > mFollowerFieldTypeMap;

            // map of leader and follower mat pdv types for assembly
            Vector< moris::Matrix< DDSMat > > mPdvMatAssemblyMap;
            moris::Matrix< DDSMat >           mPdvMatAssemblyVector;
            bool                              mPdvMatAssemblyFlag = false;

            std::map< std::pair< moris_index, gen::PDV_Type >, uint > mPdvGeoAssemblyMap;
            moris::Matrix< DDSMat >                                   mPdvGeoAssemblyVector;
            bool                                                      mPdvGeoAssemblyFlag = false;

            // Map from requested IQI Name to index.
            // I do not know if this is slow because the map is called per gauss point.
            // However as long as we go by name I do not see another way.
            moris::map< std::string, moris_index > mRequestedIQINamesAssemblyMap;

            // initialization flag for jacobian, residual, QI, dRdp, dQIdp
            bool mJacobianExist = false;
            bool mResidualExist = false;
            bool mQIExist       = false;
            bool mdRdpMatExist  = false;
            bool mdQIdpMatExist = false;

            // bool for time continuity
            bool mIsStaggered = false;

            // flag whether the set needs to be updated in every newton iteration
            bool mIsUpdateRequired = false;

            Matrix< DDRMat > mTime;

            // unique list of dof and dv types
            Vector< Vector< enum MSI::Dof_Type > >   mUniqueDofTypeListLeaderFollower;
            Vector< Vector< enum gen::PDV_Type > >   mUniqueDvTypeListLeaderFollower;
            Vector< Vector< enum mtk::Field_Type > > mUniqueFieldTypeListLeaderFollower;

            // unique list of dof and dv types. Leader and Follower are combined
            Vector< enum MSI::Dof_Type >   mUniqueDofTypeList;
            Vector< enum gen::PDV_Type >   mUniqueDvTypeList;
            Vector< enum mtk::Field_Type > mUniqueFieldTypeList;

            // pointer to the model solver interface
            Model_Solver_Interface* mModelSolverInterface = nullptr;

            // FIXME pointer to the GEN MSI interface
            MSI::Design_Variable_Interface* mDesignVariableInterface = nullptr;

            bool mIsEmptySet = false;    // FIXME this flag is a hack. find better solution

            Matrix< DDRMat >* mSetElementalValues = nullptr;
            Matrix< DDRMat >* mSetNodalValues     = nullptr;
            Matrix< DDRMat >* mSetGlobalValues    = nullptr;

            uint tNumRHS = 1;

            MSI::Equation_Model* mEquationModel = nullptr;

            //! actual pdof values. Cells are for different multi-vectors
            Vector< Matrix< DDRMat > > mPdofValues;

            //! previous pdof values
            Vector< Matrix< DDRMat > > mPreviousPdofValues;

            //! adjoint pdof values
            Vector< Matrix< DDRMat > > mAdjointPdofValues;

            //! previous adjoint pdof values
            Vector< Matrix< DDRMat > > mPreviousAdjointPdofValues;

            //! previous adjoint pdof values
            Vector< Matrix< DDRMat > > mEigenVectorPdofValues;

            friend class MSI::Equation_Object;
            friend class Element_Bulk;
            friend class Element_Sideset;
            friend class Element_Time_Sideset;
            friend class Element;

          public:
            //------------------------------------------------------------------------------
            /**
             * trivial constructor
             */
            Equation_Set() {};

            //------------------------------------------------------------------------------
            /**
             * trivial destructor
             */
            virtual ~Equation_Set() {};

            //------------------------------------------------------------------------------

            void
            set_equation_model( MSI::Equation_Model* aEquationModel )
            {
                mEquationModel = aEquationModel;
            }

            //------------------------------------------------------------------------------
            [[nodiscard]] bool is_empty_set() const { return mIsEmptySet; }

            MSI::Equation_Model*
            get_equation_model()
            {
                return mEquationModel;
            }

            //------------------------------------------------------------------------------

            [[nodiscard]] bool get_is_update_required() const { return mIsUpdateRequired; }

            //------------------------------------------------------------------------------
            /**
             * get dof type list
             * @param[ in ] aIsLeader enum for leader or follower
             */
            Vector< Vector< MSI::Dof_Type > >& get_dof_type_list(
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * @brief Resolve requested fields against this set's leader/follower groups.
             * Resolve each side independently and preserve requested field order.
             * Each selected group is expanded in its interpolation order. This
             * operation constructs a value and does not update the layout cache.
             *
             * @param[in] aDofTypes Solver request, including every component of a selected field.
             * @return Ordered local field representatives and scalar components.
             * @pre Every selected field is requested with all of its components.
             * @see Assembly_Dof_Layout
             */
            Assembly_Dof_Layout resolve_assembly_dof_layout( const Vector< Dof_Type >& aDofTypes ) const;

            //------------------------------------------------------------------------------
            /**
             * @brief Get a local layout, refreshing it when solver requests change.
             * Compare the active solver request with its cached snapshot, then
             * resolve on a change or explicit invalidation. This supports graph
             * construction before set initialization and later subsystem switches.
             *
             * @param[in] aSecondary Select slot 1 (secondary) if true, slot 0 (requested) otherwise.
             * @return Borrowed layout; do not retain it across refreshes or invalidation.
             * @pre The model-solver interface and its solver interface are attached.
             * @see invalidate_assembly_dof_layouts
             */
            const Assembly_Dof_Layout& get_assembly_dof_layout( bool aSecondary = false );

            //------------------------------------------------------------------------------
            /**
             * @brief Mark both request slots for reconstruction on their next access.
             *
             * Call when set field groups/maps change, including edits through a
             * mutable DOF-list accessor. Solver-request changes are detected by
             * get_assembly_dof_layout() without explicit invalidation. FEM set
             * initialization also invalidates both slots for a new assembly.
             */
            void invalidate_assembly_dof_layouts();

            //------------------------------------------------------------------------------
            /**
             * get dof type map
             * @param[ in ] aIsLeader enum for leader or follower
             */
            Matrix< DDSMat >& get_dof_type_map(
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get dof index for type
             * (return consecutive indices for leader/follower,
             * i.e. index for follower starts at max index for leader)
             * @param[ in ] aDofType  enum for dof type
             * @param[ in ] aIsLeader enum for leader or follower
             * @return consecutive index for dof type
             */
            sint get_dof_index_for_type(
                    enum MSI::Dof_Type   aDofType,
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get dof index for type 1
             * (return non-consecutive indices for leader/follower,
             *  i.e. index for follower restarts at 0)
             * @param[ in ]  aDofType  enum for dof type
             * @param[ in ]  aIsLeader enum for leader or follower
             * @return non-consecutive index for dof type
             */
            sint get_dof_index_for_type_1(
                    enum MSI::Dof_Type   aDofType,
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get dv type list
             * @param[ in ] aIsLeader enum for leader or follower
             */
            const Vector< Vector< gen::PDV_Type > >& get_dv_type_list(
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get dv type map
             * @param[ in ] aIsLeader enum for leader or follower
             */
            const Matrix< DDSMat >& get_dv_type_map(
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get dv index for type
             * (return consecutive indices for leader/follower,
             * i.e. index for follower starts at max index for leader)
             * @param[ in ] aDvType   enum for dv type
             * @param[ in ] aIsLeader enum for leader or follower
             * @return consecutive index for dv type
             */
            sint get_dv_index_for_type(
                    enum gen::PDV_Type   aDvType,
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get dv index for type 1
             * (return non-consecutive indices for leader/follower,
             *  i.e. index for follower restarts at 0)
             * @param[ in ]  aDvType   enum for dv type
             * @param[ in ]  aIsLeader enum for leader or follower
             * @return non-consecutive index for dv type
             */
            sint get_dv_index_for_type_1(
                    enum gen::PDV_Type   aDvType,
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get field type list
             * @param[ in ] aIsLeader enum for leader or follower
             */
            const Vector< Vector< mtk::Field_Type > >& get_field_type_list(
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get fieldtype map
             * @param[ in ] aIsLeader enum for leader or follower
             */
            const Matrix< DDSMat >& get_field_type_map(
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //------------------------------------------------------------------------------
            /**
             * get field index for type 1
             * (return non-consecutive indices for leader/follower,
             *  i.e. index for follower restarts at 0)
             * @param[ in ]  aFieldType   enum for field type
             * @param[ in ]  aIsLeader enum for leader or follower
             * @return non-consecutive index for field type
             */
            sint get_field_index_for_type_1(
                    mtk::Field_Type      aFieldType,
                    mtk::Leader_Follower aIsLeader = mtk::Leader_Follower::LEADER );

            //-------------------------------------------------------------------------------------------------
            /**
             * free matrix memory,
             * i.e. free residual and jacobian matrices
             */
            void free_matrix_memory();

            //-------------------------------------------------------------------------------------------------
            /**
             * initialize set
             */
            virtual void
            initialize_set(
                    const bool                      aIsStaggered            = false,
                    const fem::Time_Continuity_Flag aTimeContinuityOnlyFlag = fem::Time_Continuity_Flag::DEFAULT )
            {
                MORIS_ERROR( false, "Equation_Set::initialize_set - not implemented for virtual member function" );
            }

            /**
             * \brief Get the displacement for every node in the set.
             * \return A map from the node index to the displacement vector.
             */
            virtual std::unordered_map< moris_index, Vector< real > > get_nodal_displacements( const std::unordered_set< moris_index >& aRequestedNodes )
            {
                MORIS_ERROR( false, "Equation_Set::get_nodal_displacements - not implemented for virtual member function" );
                return {};
            };

            virtual void update()
            {
                MORIS_ERROR( false, "Equation_Set::update - not implemented for virtual member function" );
            };

            //-------------------------------------------------------------------------------------------------
            /**
             * free memory
             */
            virtual void
            free_memory()
            {
                MORIS_ERROR( false, "Equation_Set::free_memory - not implemented for virtual member function" );
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * finalize
             */
            virtual void
            finalize( MSI::Model_Solver_Interface* aModelSolverInterface )
            {
                MORIS_ERROR( false, "Equation_Set::finalize - not implemented for msi base class." );
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * set GEN/MSI interface
             * @param[ in ] aDesignVariableInterface a GEN/MSI interface pointer
             */
            virtual void
            set_dv_interface( MSI::Design_Variable_Interface* aDesignVariableInterface )
            {
                MORIS_ERROR( false, "Equation_Set::set_dv_interface - not implemented for msi base class." );
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * get residual
             */
            Vector< Matrix< DDRMat > >&
            get_residual()
            {
                return mResidual;
            }

            //------------------------------------------------------------------------------
            /**
             * get residual dof assembly map
             */
            Vector< moris::Matrix< DDSMat > >&
            get_res_dof_assembly_map()
            {
                return mResDofAssemblyMap;
            };

            //-------------------------------------------------------------------------------------------------
            /**
             * get QI
             */
            Vector< Matrix< DDRMat > >&
            get_QI()
            {
                return mQI;
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * get the element on the set
             * param[ out ] aElementType element type for the set
             */
            virtual fem::Element_Type
            get_element_type() const
            {
                MORIS_ERROR( false, "Equation_Set::get_element_type - not implemented for virtual member function" );
                return fem::Element_Type::END_ELEMENT_TYPE;
            }

            //------------------------------------------------------------------------------
            /**
             * get QI assembly map
             */
            moris_index get_QI_assembly_index( const std::string& aIQIName );

            //-------------------------------------------------------------------------------------------------
            /**
             * get jacobian
             */
            Matrix< DDRMat >&
            get_jacobian()
            {
                return mJacobian;
            }

            //------------------------------------------------------------------------------
            /**
             * get jacobian dof assembly map
             */
            Vector< moris::Matrix< DDSMat > >&
            get_jac_dof_assembly_map()
            {
                return mJacDofAssemblyMap;
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * get dRdp
             */
            Vector< Matrix< DDRMat > >&
            get_drdp()
            {
                return mdRdp;
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * get dRdpMat
             */
            Matrix< DDRMat >&
            get_drdpmat()
            {
                return mdRdp( 0 );
            }

            //------------------------------------------------------------------------------
            /**
             * get dRdpMat pdv assembly map
             */
            Vector< moris::Matrix< DDSMat > >&
            get_mat_pdv_assembly_map()
            {
                return mPdvMatAssemblyMap;
            }

            //------------------------------------------------------------------------------
            /**
             * get dRdpMat pdv assembly vector
             */
            Matrix< DDSMat >&
            get_mat_pdv_assembly_vector()
            {
                return mPdvMatAssemblyVector;
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * get dRdpGeo
             */
            Matrix< DDRMat >&
            get_drdpgeo()
            {
                return mdRdp( 1 );
            }

            //------------------------------------------------------------------------------
            /**
             * get dRdpGeo pdv assembly map
             */
            std::map< std::pair< moris_index, gen::PDV_Type >, uint >&
            get_geo_pdv_assembly_map()
            {
                return mPdvGeoAssemblyMap;
            }

            //------------------------------------------------------------------------------
            /**
             * get dRdpGeo pdv assembly flag
             */
            bool
            get_geo_pdv_assembly_flag()
            {
                return mPdvGeoAssemblyFlag;
            }

            //------------------------------------------------------------------------------
            /**
             * get dRdpGeo pdv assembly vector
             */
            Matrix< DDSMat >&
            get_geo_pdv_assembly_vector()
            {
                return mPdvGeoAssemblyVector;
            }

            //-----------------------------------------------------------------------------------------
            /**
             * get dQIdp
             */
            Vector< Vector< Matrix< DDRMat > > >&
            get_dqidp()
            {
                return mdQIdp;
            }

            //-----------------------------------------------------------------------------------------
            /**
             * get dQIdp for material pdv
             */
            Vector< Matrix< DDRMat > >&
            get_dqidpmat()
            {
                return mdQIdp( 0 );
            }

            //-----------------------------------------------------------------------------------------
            /**
             * get dQIdp for geometry pdv
             */
            Vector< Matrix< DDRMat > >&
            get_dqidpgeo()
            {
                return mdQIdp( 1 );
            }

            //-----------------------------------------------------------------------------------------
            /**
             * get number of requested IQI for SA on set
             * @return number of requested IQI for SA on set
             */
            virtual uint
            get_number_of_requested_IQIs()
            {
                MORIS_ERROR( false, "not implemented for base class." );
                return 0;
            }

            //-------------------------------------------------------------------------------------------------
            /**
             * get number of right hand side
             */
            uint
            get_num_rhs()
            {
                return tNumRHS;
            }

            //------------------------------------------------------------------------------
            /**
             * set model solver interface
             * @param[ in ] aModelSolverInterface a model solver interface pointer
             */
            void
            set_model_solver_interface( Model_Solver_Interface* aModelSolverInterface )
            {
                mModelSolverInterface = aModelSolverInterface;
            }

            //------------------------------------------------------------------------------
            /**
             * get model solver interface
             * @return a model solver interface pointer
             */
            Model_Solver_Interface*
            get_model_solver_interface()
            {
                return mModelSolverInterface;
            }

            //------------------------------------------------------------------------------
            /**
             * get number of equation objects
             */
            uint
            get_num_equation_objects()
            {
                return mEquationObjList.size();
            }

            //------------------------------------------------------------------------------
            /**
             * get list of equation object pointers
             */
            Vector< MSI::Equation_Object* >&
            get_equation_object_list()
            {
                return mEquationObjList;
            };

            //------------------------------------------------------------------------------
            /**
             * get unique dof type list
             * @return a unique list of dof type
             */
            const Vector< enum MSI::Dof_Type >&
            get_unique_dof_type_list()
            {
                return mUniqueDofTypeList;
            }

            //------------------------------------------------------------------------------
            /**
             * get unique dof type list
             * @return a unique list of dof type
             */
            const Vector< Vector< enum MSI::Dof_Type > >&
            get_unique_leader_follower_dof_type_list()
            {
                return mUniqueDofTypeListLeaderFollower;
            }

            //------------------------------------------------------------------------------
            /**
             * get number of unique dof types
             */
            moris::uint
            get_num_unique_dof_types()
            {
                return mUniqueDofTypeList.size();
            }

            //------------------------------------------------------------------------------
            /**
             * get unique dv type list
             * @return a unique list of dv type
             */
            const Vector< enum gen::PDV_Type >&
            get_unique_dv_type_list()
            {
                return mUniqueDvTypeList;
            }

            //------------------------------------------------------------------------------
            /**
             * get number of unique dv types
             */
            moris::uint
            get_num_unique_dv_types()
            {
                return mUniqueDvTypeList.size();
            }

            //------------------------------------------------------------------------------
            /**
             * get unique field type list
             * @return a unique list of field type
             */
            const Vector< mtk::Field_Type >&
            get_unique_field_type_list()
            {
                return mUniqueFieldTypeList;
            }

            //------------------------------------------------------------------------------
            /**
             * get number of unique field types
             */
            moris::uint
            get_num_unique_field_types()
            {
                return mUniqueFieldTypeList.size();
            }

            //------------------------------------------------------------------------------
            /**
             * get requested dof types
             */
            const Vector< enum MSI::Dof_Type >& get_requested_dof_types();

            //------------------------------------------------------------------------------
            /**
             * get secondary dof types
             */
            const Vector< enum MSI::Dof_Type >& get_secondary_dof_types();

            //------------------------------------------------------------------------------
            /**
             * create requested IQI type map
             */
            void create_requested_IQI_type_map();

            //------------------------------------------------------------------------------
            /**
             * get requested dv types
             */
            Vector< enum gen::PDV_Type > get_requested_dv_types();

            //------------------------------------------------------------------------------
            /**
             * set visualization set
             * @param[ in ] aMeshIndex
             * @param[ in ] aVisMeshSet
             * @param[ in ] aOnlyPrimaryCells
             */
            virtual void
            set_visualization_set(
                    const uint       aMeshIndex,
                    moris::mtk::Set* aVisMeshSet,
                    const bool       aOnlyPrimaryCells )
            {
                MORIS_ASSERT( false, "Equation_Set::set_visualization_set(), not implemented for base class" );
            }

            //------------------------------------------------------------------------------
            /**
             * compute quantity of interest global
             * @param[ in ] aMeshIndex   mesh index to defined IG mesh to use
             * @param[ in ] aFieldValues matrix to be filled with QI global values
             * @param[ in ] aQINames     list of QI names to compute
             */
            virtual void
            compute_quantity_of_interest_global(
                    const uint                   aMeshIndex,
                    Matrix< DDRMat >*            aFieldValues,
                    const Vector< std::string >& aQINames )
            {
                MORIS_ASSERT( false, "Equation_Set::compute_quantity_of_interest_global - not implemented for base class." );
            }

            //------------------------------------------------------------------------------
            /**
             * compute quantity of interest nodal
             * @param[ in ] aMeshIndex   mesh index to defined IG mesh to use
             * @param[ in ] aFieldValues matrix to be filled with QI nodal values
             * @param[ in ] aQINames     list of QI names to compute
             */
            virtual void
            compute_quantity_of_interest_nodal(
                    const uint                   aMeshIndex,
                    Matrix< DDRMat >*            aFieldValues,
                    const Vector< std::string >& aQINames )
            {
                MORIS_ASSERT( false, "Equation_Set::compute_quantity_of_interest_nodal - not implemented for base class." );
            }

            //------------------------------------------------------------------------------
            /**
             * compute quantity of interest elemental
             * @param[ in ] aMeshIndex          mesh index to defined IG mesh to use
             * @param[ in ] aFieldValues        matrix to be filled with QI elemental values
             * @param[ in ] aQINames            list of QI names to compute
             * @param[ in ] aOutputAverageValue whether the value is an average on the element, or the integrated quantity on the element
             */
            virtual void
            compute_quantity_of_interest_elemental(
                    const uint                   aMeshIndex,
                    Matrix< DDRMat >*            aFieldValues,
                    const Vector< std::string >& aQINames,
                    const bool                   aOutputAverageValue = true )
            {
                MORIS_ASSERT( false, "Equation_Set::compute_quantity_of_interest_elemental - not implemented for base class." );
            }

            //------------------------------------------------------------------------------

            virtual void
            populate_fields(
                    Vector< std::shared_ptr< fem::Field > >& aFieldToPopulate,
                    Vector< std::string > const &            aFieldIQINames )
            {
                MORIS_ERROR( false, "populate_fields(), no child implementation." );
            }

            //------------------------------------------------------------------------------

            virtual std::string
            get_set_name()
            {

                MORIS_ERROR( false, "get_set_name(), not implemented for base class." );
                return "";
            }

            //------------------------------------------------------------------------------
        };
        //------------------------------------------------------------------------------
    }    // namespace MSI
} /* namespace moris */

#endif /* SRC_FEM_CL_MSI_EQUATION_SET_HPP_ */
