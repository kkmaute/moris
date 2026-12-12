/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_MSI_Solver_Interface.hpp
 *
 */
#ifndef SRC_FEM_CL_MSI_SOLVER_INTERFACE_HPP_
#define SRC_FEM_CL_MSI_SOLVER_INTERFACE_HPP_

#include "cl_MSI_Model_Solver_Interface.hpp"
#include "cl_DLA_Solver_Interface.hpp"
#include "cl_FEM_Enums.hpp"

extern moris::Comm_Manager gMorisComm;

namespace moris
{
    namespace sol
    {
        class Dist_Vector;
        class SOL_Warehouse;
    }    // namespace sol

    namespace mtk
    {
        class Mesh;
    }
    namespace mdl
    {
        class Model;
    }

    namespace MSI
    {
        /**
         * @brief Connect distributed solvers to MORIS equation sets and objects.
         *
         * Solver DOF requests describe the global/subsystem field space.
         * Equation_Set resolves those requests into Assembly_Dof_Layout for local
         * assembly. Solution, adjoint and temporal-carry pointers are borrowed;
         * their owners must keep them alive while registered with this interface.
         */
        class MSI_Solver_Interface : public moris::Solver_Interface
        {
          private:
            moris::MSI::Model_Solver_Interface* mMSI    = nullptr;
            moris::MSI::Dof_Manager*            mDofMgn = nullptr;

            // pointer to solver warehouse
            std::shared_ptr< sol::SOL_Warehouse > mSolverWarehouse = nullptr;

            sol::Dist_Vector* mSolutionVector                = nullptr;
            sol::Dist_Vector* mPrevSolutionVector            = nullptr;
            sol::Dist_Vector* mAdjointSolutionVector         = nullptr;
            sol::Dist_Vector* mPreviousAdjointSolutionVector = nullptr;
            sol::Dist_Vector* mEigenSolutionVector           = nullptr;

            // Borrowed carry, owned and updated by the time solver after a complete adjoint solve.
            sol::Dist_Vector* mAdjointTimeCoupling = nullptr;

            Matrix< DDRMat > mTime;
            Matrix< DDRMat > mPrevTime;

            Vector< enum MSI::Dof_Type > mListOfDofTypes;
            Vector< enum MSI::Dof_Type > mListOfSecondaryDofTypes;

            mdl::Model* mModel = nullptr;

            std::shared_ptr< Vector< real > > mEigenValues;

          public:
            /**
             * @brief Construct a detached interface with default current/previous time intervals.
             * Attach MSI before using operations that access equation sets or DOF maps.
             */
            MSI_Solver_Interface()
            {
                mTime     = { { 0.0 }, { 1.0 } };
                mPrevTime = { { 0.0 }, { 0.0 } };
            };

            //------------------------------------------------------------------------------
            /**
             * @brief Attach MSI and register this solver interface with it.
             * @param[in] aMSI Borrowed, non-null model-solver interface.
             */
            MSI_Solver_Interface( moris::MSI::Model_Solver_Interface* aMSI )
                    : mMSI( aMSI )
                    , mDofMgn( mMSI->get_dof_manager() )
            {
                mTime     = { { 0.0 }, { 1.0 } };
                mPrevTime = { { 0.0 }, { 0.0 } };

                mMSI->set_solver_interface( this );
            };

            //------------------------------------------------------------------------------

            /** @brief Release shared resources; borrowed model/vector pointers remain caller-owned. */
            ~MSI_Solver_Interface() override {};

            //------------------------------------------------------------------------------

            /**
             * @brief Reset local histories for a new forward trajectory or adjoint sweep.
             *
             * Dispatch to every local equation object. This is a time-solver lifecycle
             * hook; ordinary assembly resets must preserve accepted forward history.
             * @param[in] aAdjointOnly If true, clear reverse carries while preserving forward
             *                        snapshots/trials; if false, clear all local history.
             */
            void reset_time_history( bool aAdjointOnly ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Dispatch acceptance of local history after a nonlinear time-slab solve.
             *
             * Call once after the complete forward slab solve. History-owning objects
             * reject a false convergence flag instead of accepting an unconverged state.
             * @param[in] aConverged Whether the nonlinear time-slab solve converged.
             */
            void commit_time_history( bool aConverged ) override;

            /**
             * @brief Register the current forward solution with this interface and the model.
             * @param[in] aSolutionVector Borrowed distributed current-slab solution.
             */
            void set_solution_vector( sol::Dist_Vector* aSolutionVector ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Register the forward solution from the preceding time slab.
             * @param[in] aSolutionVector Borrowed distributed preceding-slab solution.
             */
            void set_solution_vector_prev_time_step( sol::Dist_Vector* aSolutionVector ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Register the eigenvector solution with this interface and the model.
             * @param[in] aSolutionVector Borrowed distributed eigenvector storage.
             */
            void set_eigen_solution_vector( sol::Dist_Vector* aSolutionVector ) override;

            //--------------------------------------------------------------------------------

            /**
             * @brief Share the eigenvalue storage used by eigenvector-based evaluations.
             * @param[in] aEigenValues Shared eigenvalue list; ownership follows the shared pointer.
             */
            void set_eigen_values( const std::shared_ptr< Vector< real > >& aEigenValues ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Register the current-slab adjoint with this interface and the model.
             * @param[in] aSolutionVector Borrowed distributed adjoints, with one column per objective.
             */
            void set_adjoint_solution_vector( sol::Dist_Vector* aSolutionVector ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Register the saved adjoint from the preceding reverse-sweep iteration.
             *
             * During a backward sweep this is the later physical slab's adjoint. The
             * completed-slab carry is formed from the current adjoint before this saved
             * vector is updated; this pointer does not select the carry's adjoint source.
             * @param[in] aSolutionVector Borrowed distributed saved adjoints.
             */
            void set_previous_adjoint_solution_vector( sol::Dist_Vector* aSolutionVector ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Register the immutable temporal RHS supplied to a slab adjoint solve.
             *
             * The time solver owns this vector and updates it after the complete later
             * slab adjoint converges. For adjacent-state coupling it contains
             * \f$(\partial R^{n+1}/\partial u^n)^T\lambda^{n+1}\f$, together with
             * applicable delayed history terms. Residual evaluations only read it.
             * @param[in] aVector Borrowed distributed carry, one column per objective.
             */
            void set_adjoint_time_coupling( sol::Dist_Vector* aVector ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Access the registered temporal RHS for the current adjoint solve.
             * @return Borrowed carry pointer, or nullptr before registration. Assembly must
             *         treat the carry as fixed throughout the complete slab solve.
             */
            sol::Dist_Vector* get_adjoint_time_coupling() override
            {
                return mAdjointTimeCoupling;
            }

            //------------------------------------------------------------------------------

            /**
             * @brief Extract selected current-solution coefficients into a new distributed vector.
             * @param[in] aListOfDofTypes Fields defining the owned/shared coefficient map.
             * @param[in] aLocalCoefficientsIndices Indices into that field-restricted map.
             * @return Newly allocated solution vector; the caller owns the returned object.
             */
            sol::Dist_Vector*
            get_solution_vector(
                    const Vector< enum MSI::Dof_Type >& aListOfDofTypes,
                    Vector< moris_index > const &       aLocalCoefficientsIndices );

            //------------------------------------------------------------------------------

            /**
             * @brief Access the registered preceding-slab forward solution.
             * @return Borrowed distributed solution pointer, or nullptr before registration.
             */
            sol::Dist_Vector*
            get_solution_vector_prev_time_step() override;

            //------------------------------------------------------------------------------
            /**
             * @brief Access the registered distributed eigenvectors.
             * @return Borrowed eigenvector pointer, or nullptr before registration.
             */
            sol::Dist_Vector*
            get_eigen_solution_vector() override
            {
                return mEigenSolutionVector;
            }

            //------------------------------------------------------------------------------

            /**
             * @brief Access the shared eigenvalue storage.
             * @return Reference to the shared eigenvalue pointer.
             */
            std::shared_ptr< Vector< real > >&
            get_eigen_values() override
            {
                return mEigenValues;
            }

            //------------------------------------------------------------------------------

            /**
             * @brief Attach the model used for problem updates and output.
             * @param[in] aModel Borrowed model pointer.
             */
            void
            set_model( mdl::Model* aModel )
            {
                mModel = aModel;
            }

            /**
             * @brief Accumulate explicit and adjoint-weighted implicit criterion sensitivities.
             *
             * Delegates to the equation model with the registered state/adjoint vectors
             * and requested IQIs. Despite its historical name, both terms are evaluated.
             */
            void postmultiply_implicit_dQds() override;

            /**
             * @brief Evaluate the equation model's requested integrated quantities of interest.
             */
            void compute_IQI() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Replace the current solution by the HDF5 reference minus that solution.
             *
             * Uses the registered preceding-solution vector as reference storage,
             * overwriting its previous contents.
             * @param[in] aFilename HDF5 reference-solution filename.
             */
            void get_exact_solution_from_hdf5_and_calculate_error( const char* aFilename );

            //------------------------------------------------------------------------------

            /**
             * @brief Populate the legacy output placeholder with constant solution values.
             *
             * The current implementation fills both registered current and preceding
             * solution vectors with 5.0; it does not evaluate or write a residual.
             * @param[in] aFilename Unused legacy filename argument.
             */
            void get_residual_vector_for_output( const char* aFilename );

            //------------------------------------------------------------------------------

            /**
             * @brief Write the registered current solution to an HDF5 file.
             * @param[in] aFilename Output HDF5 filename.
             */
            void write_solution_to_hdf5_file( const char* aFilename );

            //------------------------------------------------------------------------------

            /**
             * @brief Set the current time-slab interval on this interface and the equation model.
             * @param[in] aTime Matrix containing the current slab's temporal bounds.
             */
            void set_time( const Matrix< DDRMat >& aTime ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Return the current time-slab interval.
             * @return Copy of the current temporal bounds.
             */
            Matrix< DDRMat > get_time() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Set the preceding time-slab interval on the interface and equation model.
             * @param[in] aTime Matrix containing the preceding slab's temporal bounds.
             */
            void set_previous_time( const Matrix< DDRMat >& aTime ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Return the preceding time-slab interval.
             * @return Copy of the preceding temporal bounds.
             */
            Matrix< DDRMat > get_previous_time() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Release a set's temporary matrices and leave temporal-derivative mode.
             * @param[in] aMyEquSetInd Local equation-set index whose assembly storage is released.
             */
            void free_block_memory( const uint aMyEquSetInd ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Prepare a set's local maps, requested IWGs/IQIs and assembly mode.
             *
             * The FEM set resolves the current solver requests into shared local DOF
             * layouts. Temporal mode selects previous-state differentiation; it does
             * not introduce a separate topology or projection field filter.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @param[in] aIsStaggered Use requested residual rows and secondary Jacobian columns.
             * @param[in] aTimeContinuityOnlyFlag Select the requested class of forward IWGs.
             * @param[in] aIsAdjointOffDiagonalTimeContribution Select previous-state Jacobians
             *                                                 for completed-slab adjoint coupling.
             * @see Equation_Set::get_assembly_dof_layout
             */
            void initialize_set(
                    const uint                             aMyEquSetInd,
                    const bool                             aIsStaggered,
                    const moris::fem::Time_Continuity_Flag aTimeContinuityOnlyFlag               = moris::fem::Time_Continuity_Flag::DEFAULT,
                    const bool                             aIsAdjointOffDiagonalTimeContribution = false ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Update equation sets, rebuild the equation-object list and finalize MSI.
             */
            void update_model() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Reset the equation model's assembly accumulators.
             *
             * This reset preserves the accepted time-history trajectory; history is
             * managed through reset_time_history() and commit_time_history().
             */
            void report_beginning_of_assembly() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Ask the equation model to report the completed assembly's diagnostics.
             */
            void report_end_of_assembly() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Request model output at a physical time and time-iteration stage.
             * @param[in] aOutputIndex Configured output stream/index.
             * @param[in] aTime Physical output time.
             * @param[in] aEndOfTimeIteration Whether output belongs to the end of a time iteration.
             */
            void initiate_output(
                    const uint aOutputIndex,
                    const real aTime,
                    const bool aEndOfTimeIteration ) override;

            /**
             * @brief Update the underlying problem through the attached model.
             */
            void update_problem() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Set the ordered field components requested by the active solver.
             *
             * Monolithic assembly uses these fields for both matrix axes. Staggered
             * coupling uses them for residual rows. Each set resolves its local fields
             * on access and refreshes its cached layout when this request changes.
             * @param[in] aListOfDofTypes Ordered solver request, including all selected vector components.
             */
            void
            set_requested_dof_types( const Vector< enum MSI::Dof_Type >& aListOfDofTypes ) override
            {
                mListOfDofTypes = aListOfDofTypes;
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Set the ordered secondary fields used for staggered coupling.
             *
             * These fields define Jacobian columns and the projected adjoint-product
             * space during staggered assembly. They do not replace the requested rows.
             * @param[in] aListOfDofTypes Ordered secondary request, including all selected vector components.
             */
            void
            set_secondary_dof_types( const Vector< enum MSI::Dof_Type >& aListOfDofTypes ) override
            {
                mListOfSecondaryDofTypes = aListOfDofTypes;
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the active solver's requested field-component list.
             * @return Borrowed request; set-local exclusions are applied by Equation_Set.
             */
            const Vector< enum MSI::Dof_Type >&
            get_requested_dof_types() override
            {
                return mListOfDofTypes;
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the active solver's secondary field-component list.
             * @return Borrowed secondary request, resolved independently on each set side.
             */
            const Vector< enum MSI::Dof_Type >&
            get_secondary_dof_types()
            {
                return mListOfSecondaryDofTypes;
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Configure the number of temporal coefficients for one DOF type.
             * @param[in] aDofType Physical DOF component.
             * @param[in] aNumTimeLevels Number of temporal levels/bases for this component.
             */
            void
            set_time_levels_for_type(
                    const enum Dof_Type aDofType,
                    const moris::uint   aNumTimeLevels ) override
            {
                mDofMgn->set_time_levels_for_type( aDofType, aNumTimeLevels );
            };

            //------------------------------------------------------------------------------

            // number of elements blocks on proc
            /**
             * @brief Return the number of equation sets on this MPI rank.
             * @return Local equation-set count.
             */
            moris::uint
            get_num_sets() override
            {
                return mMSI->get_num_equation_sets();
            };

            //------------------------------------------------------------------------------

            // number of elements on proc
            /**
             * @brief Return the number of equation objects on this MPI rank.
             * @return Local equation-object count, including the supported element categories.
             */
            moris::uint
            get_num_my_elements() override
            {
                return mMSI->get_num_eqn_objs();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Return the local object count for an equation set.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @return Number of equation objects in that set.
             */
            moris::uint
            get_num_equation_objects_on_set( uint aMyEquSetInd ) override
            {
                return mMSI->get_equation_set( aMyEquSetInd )->get_num_equation_objects();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Return a set's FEM element category.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @return Bulk, side, interface or temporal element type.
             */
            fem::Element_Type
            get_set_type( uint aMyEquSetInd ) override
            {
                return mMSI->get_equation_set( aMyEquSetInd )->get_element_type();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Return the number of algebraic DOFs owned by this MPI rank.
             * @return Owned algebraic DOF count.
             */
            moris::uint
            get_num_my_dofs() override
            {
                return mDofMgn->get_num_owned_adofs();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Return the RHS-column count for the current analysis.
             * @return Equation-model RHS count; adjoint columns correspond to requested objectives.
             */
            moris::uint get_num_rhs() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Return the configured number of eigenvectors.
             * @return Eigenvector count supplied by MSI.
             */
            moris::uint
            get_num_eigen_vectors() override
            {
                return mMSI->get_num_eigen_vectors();
            }

            //------------------------------------------------------------------------------

            /**
             * @brief Collectively sum the owned algebraic DOF counts over all MPI ranks.
             * @return Global algebraic DOF count; every rank must participate.
             */
            moris::uint
            get_max_num_global_dofs() override
            {
                moris::uint tNumMyDofs = mDofMgn->get_num_owned_adofs();

                // sum up all distributed dofs
                moris::uint tMaxNumGlobalDofs = sum_all( tNumMyDofs );

                return tMaxNumGlobalDofs;
            };

            //------------------------------------------------------------------------------
            // local-to-global map
            /**
             * @brief Return owned MORIS algebraic DOF IDs.
             * @return Algebraic DOF ID column vector in the DOF manager's local ordering.
             */
            moris::Matrix< DDSMat >
            get_my_local_global_map() override
            {
                return mDofMgn->get_local_adof_ids();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Return owned MORIS algebraic DOF IDs.
             * @param[in] aListOfDofTypes Ordered fields restricting the returned map.
             * @return Algebraic DOF ID column vector in the DOF manager's local ordering.
             */
            moris::Matrix< DDSMat >
            get_my_local_global_map( const Vector< enum Dof_Type >& aListOfDofTypes ) override
            {
                return mDofMgn->get_local_adof_ids( aListOfDofTypes );
            };

            //------------------------------------------------------------------------------
            /**
             * @brief Return owned/shared MORIS algebraic DOF IDs.
             * @return Algebraic DOF ID column vector in the DOF manager's local ordering.
             */
            Matrix< DDSMat >
            get_my_local_global_overlapping_map() override
            {
                return mDofMgn->get_local_overlapping_adof_ids();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Return owned/shared MORIS algebraic DOF IDs.
             * @param[in] aListOfDofTypes Ordered fields restricting the returned map.
             * @return Algebraic DOF ID column vector in the DOF manager's local ordering.
             */
            Matrix< DDSMat >
            get_my_local_global_overlapping_map( const Vector< enum Dof_Type >& aListOfDofTypes ) override
            {
                return mDofMgn->get_local_overlapping_adof_ids( aListOfDofTypes );
            };

            //------------------------------------------------------------------------------
            /**
             * @brief Return ordered MORIS algebraic assembly IDs.
             * @param[in] aMyElementInd Rank-local equation-object index across sets.
             * @param[out] aElementTopology MORIS algebraic IDs in the active local layout order.
             */
            void
            get_element_topology(
                    const moris::uint& aMyElementInd,
                    Matrix< DDSMat >&  aElementTopology ) override
            {
                mMSI->get_eqn_obj( aMyElementInd )
                        ->get_equation_obj_dof_ids( aElementTopology );
            };

            //------------------------------------------------------------------------------
            /**
             * @brief Return ordered MORIS algebraic assembly IDs.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @param[in] aMyElementInd Local equation-object index within that set.
             * @param[out] aElementTopology MORIS algebraic IDs in the active local layout order.
             */
            void
            get_element_topology(
                    const moris::uint& aMyEquSetInd,
                    const moris::uint& aMyElementInd,
                    Matrix< DDSMat >&  aElementTopology ) override
            {
                mMSI->get_equation_set( aMyEquSetInd )
                        ->get_equation_object_list()( aMyElementInd )
                        ->get_equation_obj_dof_ids( aElementTopology );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Return the explicit constrained-ID list exposed by this interface.
             * @return Empty matrix; this interface does not supply explicit constraint IDs here.
             */
            Matrix< DDUMat >
            get_constrained_Ids() override
            {
                // Matrix< DDUMat > tLocalConstrIds;// = mDofMgn->get_full_to_free_constraints();
                return Matrix< DDUMat >( 0, 0 );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Identify corner DOFs for supported nodal Cartesian BDDC subdomains.
             * @return MORIS algebraic DOF IDs at detected subdomain corners.
             */
            Matrix< DDSMat > get_subdomain_corner_dof_ids() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Evaluate the projected element operator (transposed for adjoints).
             * @param[in] aMyElementInd Rank-local equation-object index across sets.
             * @param[out] aElementMatrix Projected algebraic element matrix.
             */
            void
            get_equation_object_operator(
                    const moris::uint& aMyElementInd,
                    Matrix< DDRMat >&  aElementMatrix ) override
            {
                // mMSI->get_eqn_obj( aMyElementInd )->set_time( mTime );
                mMSI->get_eqn_obj( aMyElementInd )
                        ->get_egn_obj_jacobian( aElementMatrix );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Evaluate the projected element operator (transposed for adjoints).
             * @param[in] aMyEquSetInd Local equation-set index.
             * @param[in] aMyElementInd Local equation-object index within that set.
             * @param[out] aElementMatrix Projected algebraic element matrix.
             */
            void
            get_equation_object_operator(
                    const moris::uint& aMyEquSetInd,
                    const moris::uint& aMyElementInd,
                    Matrix< DDRMat >&  aElementMatrix ) override
            {
                // mMSI->get_equation_set( aMyEquSetInd )->get_equation_object_list()( aMyElementInd )->set_time( mTime );
                mMSI->get_equation_set( aMyEquSetInd )
                        ->get_equation_object_list()( aMyElementInd )
                        ->get_egn_obj_jacobian( aElementMatrix );
            };
            //------------------------------------------------------------------------------

            /**
             * @brief Evaluate projected forward residuals or adjoint criterion RHS columns.
             * @param[in] aMyElementInd Rank-local equation-object index across sets.
             * @param[out] aElementRHS Projected RHS column vectors, one per active RHS.
             */
            void
            get_equation_object_rhs(
                    const moris::uint&          aMyElementInd,
                    Vector< Matrix< DDRMat > >& aElementRHS ) override
            {
                mMSI->get_eqn_obj( aMyElementInd )
                        ->get_equation_obj_residual( aElementRHS );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Evaluate projected forward residuals or adjoint criterion RHS columns.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @param[in] aMyElementInd Local equation-object index within that set.
             * @param[out] aElementRHS Projected RHS column vectors, one per active RHS.
             */
            void
            get_equation_object_rhs(
                    const moris::uint&          aMyEquSetInd,
                    const moris::uint&          aMyElementInd,
                    Vector< Matrix< DDRMat > >& aElementRHS ) override
            {
                mMSI->get_equation_set( aMyEquSetInd )
                        ->get_equation_object_list()( aMyElementInd )
                        ->get_equation_obj_residual( aElementRHS );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Form the projected adjoint RHS contribution from secondary-field coupling.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @param[in] aMyElementInd Local equation-object index within that set.
             * @param[out] aElementRHS Secondary-space RHS column vectors, one per objective.
             */
            void
            get_equation_object_staggered_rhs(
                    const moris::uint&          aMyEquSetInd,
                    const moris::uint&          aMyElementInd,
                    Vector< Matrix< DDRMat > >& aElementRHS ) override
            {
                mMSI->get_equation_set( aMyEquSetInd )
                        ->get_equation_object_list()( aMyElementInd )
                        ->get_staggered_equation_obj_residual( aElementRHS );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Form the completed-slab temporal adjoint carry on one equation object.
             *
             * Uses the converged current-slab adjoint and previous-state Jacobian,
             * then adds delayed local-history contributions before projection. This
             * may advance reverse history and must run once per completed slab,
             * not on every nonlinear or linear residual evaluation.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @param[in] aMyElementInd Local equation-object index within that set.
             * @param[out] aElementRHS Projected previous-state RHS columns, one per objective.
             */
            void
            get_equation_object_off_diag_rhs(
                    const moris::uint&          aMyEquSetInd,
                    const moris::uint&          aMyElementInd,
                    Vector< Matrix< DDRMat > >& aElementRHS ) override
            {
                mMSI->get_equation_set( aMyEquSetInd )
                        ->get_equation_object_list()( aMyElementInd )
                        ->get_equation_obj_off_diagonal_residual( aElementRHS );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Evaluate the projected element operator and RHS together.
             * @param[in] aMyElementInd Rank-local equation-object index across sets.
             * @param[out] aElementMatrix Projected algebraic element matrix.
             * @param[out] aElementRHS Projected RHS column vectors, one per active RHS.
             */
            void
            get_equation_object_operator_and_rhs(
                    const moris::uint&          aMyElementInd,
                    Matrix< DDRMat >&           aElementMatrix,
                    Vector< Matrix< DDRMat > >& aElementRHS ) override
            {
                // mMSI->get_eqn_obj( aMyElementInd )->set_time( mTime );
                mMSI->get_eqn_obj( aMyElementInd )
                        ->get_egn_obj_jacobian_and_residual( aElementMatrix, aElementRHS );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Evaluate the projected element operator and RHS together.
             * @param[in] aMyEquSetInd Local equation-set index.
             * @param[in] aMyElementInd Local equation-object index within that set.
             * @param[out] aElementMatrix Projected algebraic element matrix.
             * @param[out] aElementRHS Projected RHS column vectors, one per active RHS.
             */
            void
            get_equation_object_operator_and_rhs(
                    const moris::uint&          aMyEquSetInd,
                    const moris::uint&          aMyElementInd,
                    Matrix< DDRMat >&           aElementMatrix,
                    Vector< Matrix< DDRMat > >& aElementRHS ) override
            {
                // mMSI->get_equation_set( aMyEquSetInd )->get_equation_object_list()( aMyElementInd )->set_time( mTime );
                mMSI->get_equation_set( aMyEquSetInd )
                        ->get_equation_object_list()( aMyElementInd )
                        ->get_egn_obj_jacobian_and_residual( aElementMatrix, aElementRHS );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the mesh supplying multigrid metadata.
             * @return Borrowed MSI mesh pointer.
             */
            mtk::Mesh*
            get_mesh_pointer_for_multigrid() override
            {
                return mMSI->get_mesh_pointer_for_multigrid();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Translate external fine-level indices through MSI multigrid maps.
             * @param[in] aLevel Multigrid level.
             * @param[in] aExtFineIndices External fine-level indices.
             * @param[in] aTypeTimeIdentifier DOF-type/time-level identifier.
             * @param[out] aInternalFineIndices Corresponding internal fine-level indices.
             */
            void
            read_multigrid_maps(
                    const moris::uint              aLevel,
                    const moris::Matrix< DDSMat >& aExtFineIndices,
                    const moris::sint              aTypeTimeIdentifier,
                    moris::Matrix< DDSMat >&       aInternalFineIndices ) override
            {
                mMSI->get_msi_multigrid_pointer()->read_multigrid_maps( aLevel, aExtFineIndices, aTypeTimeIdentifier, aInternalFineIndices );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the multigrid identifier lists.
             * @return Borrowed per-level identifier matrices owned by MSI multigrid.
             */
            const Vector< Matrix< DDSMat > >&
            get_lists_of_multigrid_identifiers() override
            {
                return mMSI->get_msi_multigrid_pointer()->get_lists_of_multigrid_identifiers();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the multigrid external-index lists.
             * @return Borrowed per-level external-index matrices.
             */
            const Vector< Matrix< DDUMat > >&
            get_lists_of_ext_index_multigrid() override
            {
                return mMSI->get_msi_multigrid_pointer()->get_lists_of_ext_index_multigrid();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the hierarchy of MSI multigrid maps.
             * @return Borrowed multigrid mapping matrices.
             */
            const Vector< Vector< Matrix< DDSMat > > >&
            get_multigrid_map() override
            {
                return mMSI->get_msi_multigrid_pointer()->get_multigrid_map();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the remaining-DOF counts for multigrid levels.
             * @return Borrowed matrix of remaining-DOF counts.
             */
            const moris::Matrix< DDUMat >&
            get_number_remaining_dofs() override
            {
                return mMSI->get_msi_multigrid_pointer()->get_number_remaining_dofs();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access the mapping from type/time identifiers to DOF types.
             * @return Borrowed DOF-manager mapping matrix.
             */
            const Matrix< DDSMat >&
            get_type_time_identifier_to_type_map() override
            {
                return mDofMgn->get_typetime_identifier_to_type_map();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Map a DOF-manager type index to its underlying discretization mesh.
             * @param[in] aDofType Consecutive DOF-manager type index, not a Dof_Type enum value.
             * @return Interpolation/discretization mesh index configured for that DOF type.
             */
            moris::sint
            get_adof_index_for_type( moris::uint aDofType ) override
            {
                return mMSI->get_adof_index_for_type( aDofType );
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Evaluate quantities of interest on one local equation object.
             * @param[in] aMySetInd Local equation-set index.
             * @param[in] aMyEquationObjectInd Local object index within the set.
             */
            void
            calculate_criteria(
                    const moris::uint& aMySetInd,
                    const moris::uint& aMyEquationObjectInd ) override
            {
                mMSI->get_equation_set( aMySetInd )->get_equation_object_list()( aMyEquationObjectInd )->compute_QI();
            };

            //------------------------------------------------------------------------------

            /**
             * @brief Access quantities of interest accumulated on a local set.
             * @param[in] aMySetInd Local equation-set index.
             * @return Borrowed set QI matrices.
             */
            const Vector< moris::Matrix< DDRMat > >& get_criteria( const moris::uint& aMySetInd ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Select the named quantities of interest used by the equation model.
             * @param[in] aIQINames Ordered requested IQI names.
             */
            void set_requested_IQI_names( const Vector< std::string >& aIQINames ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Share the solver warehouse supplying backend and solver configuration.
             * @param[in] aSolverWarehouse Shared warehouse pointer.
             */
            void
            set_solver_warehouse( const std::shared_ptr< sol::SOL_Warehouse >& aSolverWarehouse ) override;

            //------------------------------------------------------------------------------

            /**
             * @brief Build owned-row diagonal/off-diagonal preallocation counts from DOF connectivity.
             *
             * Combines local connectivity with shared-DOF connectivity from neighboring
             * ranks. All ranks participating in the solver communicator must call it.
             */
            void compute_sparsity_pattern() override;

            //------------------------------------------------------------------------------

            /**
             * @brief Estimate initial connectivity capacity from the first nonempty object.
             * @return Its algebraic topology size multiplied by the model's spatial dimension.
             */
            virtual uint estimate_number_of_nonzero_columns();

            //-------------------------------------------------------------------------------

            /**
             * @brief Exchange shared algebraic-DOF connectivity with neighboring MPI ranks.
             * @param[in] aSharedAdofConn Connectivity indexed by neighbor, shared DOF and connected DOF.
             * @param[out] aAdofConnectivityReceive Received connected-DOF lists, flattened per neighbor.
             * @param[out] aAdofConnectivityOffsetReceive Offsets delimiting each received shared-DOF list.
             * @param[in] aCommCell Ordered neighboring MPI ranks used by the exchange.
             */
            void communicate_shared_adof_connectivity(
                    Vector< Vector< Vector< uint > > > const & aSharedAdofConn,
                    Vector< Vector< uint > >&                  aAdofConnectivityReceive,
                    Vector< Vector< uint > >&                  aAdofConnectivityOffsetReceive,
                    Vector< moris_index > const &              aCommCell );
        };
    }    // namespace MSI
}    // namespace moris

#endif /* SRC_FEM_CL_MSI_SOLVER_INTERFACE_HPP_ */
