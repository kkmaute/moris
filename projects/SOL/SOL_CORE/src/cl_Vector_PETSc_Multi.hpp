
/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Vector_PETSc_Multi.hpp
 *
 */

#pragma once

#include <memory>

#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"

//#include "cl_MatrixPETSc.hpp"
#include "cl_SOL_Dist_Vector.hpp"
#include "cl_SOL_Dist_Map.hpp"

#include "cl_Map_PETSc.hpp"
#include "cl_SOL_Dist_Map_Custom.hpp"

namespace moris
{
    /**
     * @brief Distributed RHS columns stored as a PETSc dense matrix.
     *
     * An owned map creates a row-distributed MATDENSE on PETSC_COMM_WORLD.
     * Its PETSc column ownership lengths sum to the global RHS count, while
     * local dense storage retains every RHS column for each locally owned row.
     * A full map instead creates a sequential matrix on PETSC_COMM_SELF with
     * local owned/shared rows, including ghost copies in the map's local order.
     *
     * Application DOF IDs are translated through Dist_Map_Custom; they are not
     * interchangeable with PETSc global row numbers or full-map local indices.
     * The native matrix is owned. Map ownership is optional at construction.
     */
    class MultiVector_PETSc : public moris::sol::Dist_Vector
    {
      private:
        /** @brief Application/PETSc row mapping; owned only when mManageMap is true. */
        Dist_Map_Custom* mMap;

        /** @brief Owned dense PETSc matrix; rows are DOFs and columns are RHS vectors. */
        Mat mPetscVector = nullptr;

        /**
         * @brief Replicated global constraint mask indexed by mapped PETSc row ID.
         *
         * Built collectively for owned-map vectors. A value of one suppresses
         * that row during both additive and replacement assembly in every RHS.
         */
        moris::Matrix< DDUMat > mDirichletBCVec;

        /** @brief Configured dense RHS-column count used by this implementation. */
        uint mNumVectors = 1;

        struct Import_Plan;
        std::unique_ptr< Import_Plan > mImportPlan;

        /** @brief Copy all RHS columns using a cached, layout-compatible scatter. */
        void copy_from( MultiVector_PETSc& aSource, bool aRequireAllIds = true );

        /**
         * @brief Propagate constrained application DOFs into a replicated PETSc-row mask.
         *
         * Translate the local constraint IDs, gather constraints from all ranks,
         * and mark rows even on ranks that did not report the constraint themselves.
         * @param[in,out] aDirichletBCVec Preallocated, initially zero global-row mask to mark.
         * @param[in] aMyConstraintDofs Locally reported constrained MORIS/application IDs.
         * @note Collective on PETSC_COMM_WORLD, including ranks with an empty constraint list.
         */
        void dirichlet_BC_vector(
                moris::Matrix< DDUMat >&       aDirichletBCVec,
                const moris::Matrix< DDUMat >& aMyConstraintDofs );

      protected:

      public:
        /**
         * @brief Allocate the dense multivector on an owned or local full map.
         * @param[in] aInput Solver interface supplying constraints for the owned-map branch.
         * @param[in] aMap Non-null Dist_Map_Custom passed through the distributed-map interface.
         * @param[in] aNumVectors Positive number of global RHS columns.
         * @param[in] aManageMap Transfer map ownership if true; otherwise borrow it.
         * @pre A borrowed map outlives this vector. The solver interface is valid when
         *      constructing an owned-map vector.
         * @note Owned-map construction is collective on PETSC_COMM_WORLD, including ranks
         *       with no owned rows or constraints. Full-map storage is rank-local.
         */
        MultiVector_PETSc(
                moris::Solver_Interface* aInput,
                sol::Dist_Map*           aMap,
                const sint               aNumVectors,
                bool                     aManageMap = false );

        /**
         * @brief Destroy the native matrix and delete the map if ownership was requested.
         * @note Native matrix destruction follows its communicator: collective for the
         *       owned distributed layout, local for a full-map matrix on PETSC_COMM_SELF.
         */
        ~MultiVector_PETSc() override;

        /**
         * @brief Access the map supplied at construction.
         * @return Borrowed distributed-map pointer; ownership is unchanged.
         */
        sol::Dist_Map*
        get_map() override
        {
            return dynamic_cast< sol::Dist_Map* >( mMap );
        }

        /**
         * @brief Unsupported reference-based scalar access for this PETSc backend.
         * @param[in] aGlobalId Requested application global row ID; unused by this implementation.
         * @param[in] aVectorIndex Requested zero-based RHS column; unused by this implementation.
         * @return No valid entry reference; this method reports a MORIS error.
         * @see extract_copy
         * @see extract_my_values
         */
        real& operator()( sint aGlobalId, uint aVectorIndex = 0 ) override;

        /**
         * @brief Add contributions to one RHS column using application DOF IDs.
         *
         * Translate application IDs to PETSc global rows, suppress constrained rows
         * using the collectively propagated PETSc-row mask, and ignore negative
         * mapped rows. Values are queued for vector_global_assembly().
         * @param[in] aGlobalIds Column vector of MORIS/application DOF IDs.
         * @param[in] aValues One contribution per ID, in the same order.
         * @param[in] aVectorIndex Zero-based destination RHS column.
         * @pre The vector uses an owned map with an initialized constraint mask; ID/value
         *      counts agree and the destination column exists.
         * @note Insertion is noncollective. Complete assembly collectively before switching
         *       between ADD_VALUES and INSERT_VALUES or consuming assembled entries.
         */
        void sum_into_global_values(
                const moris::Matrix< DDSMat >& aGlobalIds,
                const moris::Matrix< DDRMat >& aValues,
                const uint&                    aVectorIndex = 0 ) override;

        /**
         * @brief Add contributions to one RHS column using application DOF IDs.
         * @param[in] aGlobalIds Unused application ID list.
         * @param[in] aValues Unused contribution values.
         * @param[in] aVectorIndex Unused RHS-column argument.
         * @note This MORIS Vector-based overload is not implemented and reports an error;
         *       use the Matrix-based overload.
         */
        void sum_into_global_values(
                const Vector< sint >&          aGlobalIds,
                const moris::Matrix< DDRMat >& aValues,
                const uint&                    aVectorIndex = 0 ) override;

        /**
         * @brief Replace entries in one RHS column using application DOF IDs.
         *
         * Translate application IDs to PETSc global rows, suppress constrained rows
         * using the collectively propagated PETSc-row mask, and ignore negative
         * mapped rows. Values are queued for vector_global_assembly().
         * @param[in] aGlobalIds Column vector of MORIS/application DOF IDs.
         * @param[in] aValues One contribution per ID, in the same order.
         * @param[in] aVectorIndex Zero-based destination RHS column.
         * @pre The vector uses an owned map with an initialized constraint mask; ID/value
         *      counts agree and the destination column exists.
         * @note Insertion is noncollective. Complete assembly collectively before switching
         *       between ADD_VALUES and INSERT_VALUES or consuming assembled entries.
         */
        void replace_global_values(
                const moris::Matrix< DDSMat >& aGlobalIds,
                const moris::Matrix< DDRMat >& aValues,
                const uint&                    aVectorIndex = 0 ) override;

        /**
         * @brief Replace entries in one RHS column using application DOF IDs.
         * @param[in] aGlobalIds Unused application ID list.
         * @param[in] aValues Unused contribution values.
         * @note This MORIS Vector-based overload is not implemented and reports an error;
         *       use the Matrix-based overload.
         */
        void replace_global_values(
                const Vector< sint >& aGlobalIds,
                const Vector< real >& aValues ) override;

        /**
         * @brief Complete pending PETSc insertions with final matrix assembly.
         *
         * Finish an insertion phase before switching between additive and replacement
         * insertion modes or using assembled values in subsequent operations.
         * @note Collective on the native matrix communicator; ranks with no contributions
         *       must participate for distributed owned-map vectors.
         */
        void vector_global_assembly() override;

        /**
         * @brief Update all RHS columns on matching distributed DOF layouts.
         *
         * Evaluates \f$\mathrm{this}=aScaleA\,aVecA+aScaleThis\,\mathrm{this}\f$ using
         * PETSc matrix scaling and addition. This method does not transfer between maps.
         * @param[in] aScaleA Source multiplier.
         * @param[in] aVecA PETSc source multivector with the same ordered row layout and RHS count.
         * @param[in] aScaleThis Multiplier of the existing destination entries.
         * @pre Source and destination have the same map kind, compatible PETSc ownership,
         *      and identical local application-ID ordering. Source does not alias this vector.
         * @note Participate consistently on the matrix communicator. Use add_vector() when
         *       a global-ID-based transfer/restriction is required.
         */
        void vec_plus_vec(
                const moris::real& aScaleA,
                sol::Dist_Vector&  aVecA,
                const moris::real& aScaleThis ) override;

        /**
         * @brief Add every source RHS column after transfer by MORIS/application DOF ID.
         *
         * Populate a destination-layout workspace with INSERT_VALUES and add it to
         * this vector. Source columns are accessed read-only during transfer. One
         * scatter pattern is reused across RHS columns; ghost copies are not summed
         * as independent contributions. Operand/map validation precedes destination
         * modification and is performed on every participating rank.
         * @param[in] aSourceVec PETSc source multivector with the same RHS count.
         * @param[in,out] aWorkspace PETSc scratch multivector, overwritten by the transfer.
         * @pre Workspace has the destination's map kind, ordered local IDs, compatible
         *      PETSc ownership and RHS count, and aliases neither source nor destination.
         * @pre Every destination ID exists in the source map. A rank-local full source
         *      must contain every locally requested ID in that rank's own source copy.
         * @note Collective on the MORIS communicator, including ranks with no destination
         *       rows and calls involving full-map storage. A source full map provides local
         *       copies; an owned source supports transfers from remote owning ranks.
         */
        void add_vector( sol::Dist_Vector& aSourceVec, sol::Dist_Vector& aWorkspace ) override;

        /** @brief Scale every RHS column. */
        void scale_vector( const moris::real& aValue ) override;

        /** @brief Scale the selected zero-based RHS column. */
        void scale_vector(
                const moris::real& aValue,
                const moris::uint& aVecIndex ) override;

        /**
         * @brief Import source values into the destination without summing ghost copies.
         *
         * Copies every RHS column by MORIS ID, including same-kind maps. Reuses
         * scatter metadata while the native source and destination layouts remain
         * unchanged; constructing a new source invalidates the cached plan.
         * @param[in] aSourceVec PETSc source with the same RHS count.
         * Owned subsystem imports into a full vector replace matching IDs and
         * preserve unrelated fields. Other transfers require every destination
         * ID in the source; full sources supply their local copy only.
         * @pre Maps remain immutable for the lifetime of their vectors.
         * @note Collective across the world/scatter communicator, including empty ranks.
         *       Use add_vector() for addition rather than replacement.
         */
        void import_local_to_global(
                sol::Dist_Vector& aSourceVec ) override;

        //-----------------------------------------------------------------------------
        /**
         * @brief Import source values into the destination without summing ghost copies.
         *
         * Scatter an owned native PETSc vector into one column of this rank's full
         * owned/shared copy, using the source map's application-to-PETSc mapping.
         * @param[in] aSourceVec Borrowed owned-row PETSc source vector, such as a SLEPc eigenvector.
         * @param[in] aVecIndex Zero-based destination RHS column.
         * @param[in] tSourceMap Borrowed source map providing owned/shared IDs and PETSc row numbers.
         * @pre The destination has a full map containing every requested source-map ID,
         *      the source Vec matches tSourceMap, and the destination column exists.
         * @note Uses INSERT_VALUES, not additive accumulation; the source is unchanged.
         *       All ranks in the world/scatter communicator must participate.
         */
        void import_local_to_global( Vec aSourceVec, uint aVecIndex, Dist_Map_Custom* tSourceMap );

        //-----------------------------------------------------------------------------

        /**
         * @brief Clear the native matrix, then optionally shift its diagonal.
         * @param[in] aValue Zero clears every entry. A nonzero value is placed on the
         *                   matrix diagonal after clearing; it does not fill every RHS entry.
         * @note This is the current MatZeroEntries/MatShift implementation, not a general
         *       nonzero scalar fill of a multivector. Participate on the matrix communicator.
         */
        void vec_put_scalar( const moris::real& aValue ) override;

        /**
         * @brief Populate the dense matrix with PETSc random values.
         * @note Creates a PETSCRAND context on PETSC_COMM_WORLD, so all world ranks must
         *       participate even when the stored matrix uses a local full map.
         */
        void random() override;

        /**
         * @brief Return the number of native rows stored on this rank per RHS column.
         * @return Owned-row count for an owned map, owned/shared count for a full map.
         */
        moris::sint vec_local_length() const override;

        /**
         * @brief Return the native matrix's global row count per RHS column.
         * @return Distributed global row count for an owned map. A full-map matrix is
         *         sequential, so this returns its rank-local owned/shared row count.
         */
        moris::sint vec_global_length() const override;

        /**
         * @brief Compute a Euclidean norm for each RHS column on the matrix communicator.
         * @return RHS-column norms. Owned-map norms are global distributed norms;
         *         full-map norms cover only that rank's sequential owned/shared copy.
         * @note Collective on the native matrix communicator.
         */
        Vector< moris::real > vec_norm2() override;

        /**
         * @brief Copy native local values into caller-owned MORIS storage.
         * @param[out] LHSValues Matrix of size vec_local_length()-by-configured-RHS-count,
         *                       in native local row and RHS-column order; no alias is retained.
         * @note Owned maps return local owned rows; full maps return their local owned/shared
         *       rows. No remote values are gathered by this copy.
         */
        void extract_copy( moris::Matrix< DDRMat >& LHSValues ) override;

        /**
         * @brief Copy native local values into caller-owned MORIS storage.
         * @param[out] aVector Unused destination argument.
         * @note This overload is not implemented and reports an error; use the Matrix overload.
         */
        void extract_copy( Vector< real >& aVector ) override;

        /**
         * @brief Extract application-ID rows from every column of a local full-map vector.
         *
         * Translate application IDs into full-map local indices and read each native
         * column. No remote rows are fetched through this accessor.
         * @param[in] aNumIndices Number of requested rows.
         * @param[in] aGlobalBlockRows MORIS/application row IDs, with exactly aNumIndices entries.
         * @param[in] aBlockRowOffsets Compatibility argument; must be zero.
         * @param[out] LHSValues One aNumIndices-by-1 matrix per RHS column, in requested row order.
         * @pre This vector has a full map and every requested row exists in its local copy.
         */
        void extract_my_values( const moris::uint&      aNumIndices,
                const moris::Matrix< DDSMat >&          aGlobalBlockRows,
                const moris::uint&                      aBlockRowOffsets,
                Vector< moris::Matrix< DDRMat > >& LHSValues ) override;

        /**
         * @brief Display the native dense matrix through PETSC_VIEWER_STDOUT_WORLD.
         * @pre The matrix communicator is compatible with the world viewer.
         * @note Collective on the viewer/matrix communicator.
         */
        void print() const override;

        /**
         * @brief Compatibility placeholder; currently performs no output.
         * @param[in] aFilename Unused output filename; no Matrix Market file is written.
         */
        void save_vector_to_matrix_market_file( const char* aFilename ) override{};

        /**
         * @brief Write the native matrix using PETSc's ASCII Matlab viewer format.
         * @param[in] aFilename Output path shared by participating ranks.
         * @pre The native matrix is compatible with the PETSC_COMM_WORLD viewer.
         * @note Collective on PETSC_COMM_WORLD.
         */
        void save_vector_to_matlab_file( const char* aFilename ) override;

        /**
         * @brief Write the native dense matrix to HDF5 under the name Res_Vec.
         * @param[in] aFilename Output HDF5 path shared by participating ranks.
         * @pre The native matrix is compatible with the PETSC_COMM_WORLD viewer.
         * @note Collective on PETSC_COMM_WORLD; this does not serialize the MORIS map.
         */
        void save_vector_to_HDF5( const char* aFilename ) override;

        /**
         * @brief Load the HDF5 object Res_Vec into the existing native matrix.
         * @param[in] aFilename Input HDF5 path shared by participating ranks.
         * @param[in] aGroupName Unused compatibility argument; the object name remains Res_Vec.
         * @param[in] aVectorindex Unused compatibility argument; no individual column is selected.
         * @pre The stored matrix matches the registered map and configured RHS count;
         *      this method does not rebuild the MORIS map or update that configured count.
         * @note Collective on PETSC_COMM_WORLD. Loading can replace native value storage;
         *       do not retain borrowed PETSc array/column views across the load.
         */
        void read_vector_from_HDF5(
                const char* aFilename,
                std::string aGroupName   = "LHS",
                sint        aVectorindex = 0 ) override;

        /**
         * @brief Unsupported compatibility diagnostic; reports an assertion failure when enabled.
         */
        void check_vector();

        /**
         * @brief Unsupported unrestricted raw-value access for the PETSc multivector.
         * @return No valid value buffer; reports a MORIS error instead.
         * @note Use extraction for copies, or paired PETSc borrow/restore operations on
         *       get_petsc_vector() when native array or column access is necessary.
         */
        moris::real* get_values_pointer() override;

        //-----------------------------------------------------------------------------

        /**
         * @brief Access the owned dense PETSc matrix without transferring ownership.
         * @return Borrowed Mat handle, mutable even through the const overload.
         * @note Do not destroy the handle. Follow PETSc's paired borrow/restore rules for
         *       array and column views, and release views before assembly, loading or destruction.
         */
        virtual Mat
        get_petsc_vector()
        {
            return mPetscVector;
        };

        /**
         * @brief Access the owned dense PETSc matrix without transferring ownership.
         * @return Borrowed Mat handle, mutable even through the const overload.
         * @note Do not destroy the handle. Follow PETSc's paired borrow/restore rules for
         *       array and column views, and release views before assembly, loading or destruction.
         */
        virtual Mat
        get_petsc_vector() const
        {
            return mPetscVector;
        };
    };
}    // namespace moris
