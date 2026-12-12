/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Vector_Epetra.hpp
 *
 */

#ifndef SRC_DISTLINALG_VECTOREPETRA_HPP_
#define SRC_DISTLINALG_VECTOREPETRA_HPP_

// MORIS header files.
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_Communication_Tools.hpp"    // COM/src

// C++ system files
#include <cstdio>
#include <iostream>

// Project header files
#include "cl_Map_Epetra.hpp"
#include "cl_SOL_Dist_Vector.hpp"
#include "cl_SOL_Dist_Map.hpp"

namespace moris
{
    /**
     * @brief Epetra finite-element multivector implementation of sol::Dist_Vector.
     *
     * Owns the native Epetra multivector and any cached importer. The map is
     * borrowed unless map ownership is requested at construction. Columns
     * represent separate RHS vectors sharing one distributed row layout.
     *
     * Local entry access/extraction does not communicate. Global assembly,
     * map imports, global norms and distributed file I/O require participation
     * from the ranks in the relevant Epetra communicator. Ranks with no local
     * contributions must still participate in collective operations.
     */
    class Vector_Epetra : public sol::Dist_Vector
    {
      private:
        /** @brief Row map; deleted by this object only when mManageMap is true. */
        Map_Epetra* mMap = nullptr;

        /** @brief Owned native multivector, initially constructed as an Epetra_FEVector. */
        Epetra_MultiVector* mEpetraVector = nullptr;

        /** @brief Borrowed pointer into native local column storage; refreshed after HDF5 loading. */
        moris::real* mValuesPtr;

        /** @brief Whether construction selected the map's free-point layout. */
        const bool mVecBuildWithPointMap;

      protected:

      public:
        /**
         * @brief Allocate an Epetra finite-element multivector on the selected row map.
         * @param[in] aMapClass Non-null Map_Epetra passed through the distributed-map interface.
         * @param[in] aNumVectors Number of RHS columns to allocate.
         * @param[in] aPointMap Use the map's point layout if true, its application layout otherwise.
         * @param[in] aManageMap Transfer map ownership to this object if true; otherwise borrow it.
         * @pre The selected native map exists. A borrowed map outlives this vector.
         */
        Vector_Epetra(
                sol::Dist_Map* aMapClass,
                const sint     aNumVectors,
                bool           aPointMap  = false,
                bool           aManageMap = false );

        /**
         * @brief Delete native vector storage, the cached importer and any owned map.
         *
         * Borrowed maps are retained. Previously returned native pointers, entry
         * references and value pointers must not be used after destruction.
         */
        ~Vector_Epetra() override;

        /**
         * @brief Access a locally stored entry using an application-map global ID.
         * @param[in] aGlobalId MORIS/application global row ID present on this rank's map.
         * @param[in] aVectorIndex Zero-based RHS column index.
         * @return Mutable reference to the local entry; no communication or ownership transfer.
         * @pre The row is locally present, the column exists, and application-map local
         *      row ordering is compatible with the selected native vector layout.
         */
        real& operator()( sint aGlobalId, uint aVectorIndex = 0 ) override;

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
         * @brief Access the native Epetra multivector without transferring ownership.
         * @return Borrowed mutable pointer, including through the const overload.
         * @note Reloading from HDF5 replaces the native object and invalidates this pointer.
         */
        Epetra_MultiVector*
        get_epetra_vector()
        {
            return mEpetraVector;
        }

        /**
         * @brief Access the native Epetra multivector without transferring ownership.
         * @return Borrowed mutable pointer, including through the const overload.
         * @note Reloading from HDF5 replaces the native object and invalidates this pointer.
         */
        Epetra_MultiVector*
        get_epetra_vector() const
        {
            return mEpetraVector;
        }

        /**
         * @brief Replace entries using IDs in the active native Epetra row map.
         *
         * Unlike sum_into_global_values(), replacement does not translate MORIS
         * IDs into free-point IDs. Supply point-map IDs for a point-map vector.
         * Call vector_global_assembly() on all ranks to complete FE assembly.
         * @param[in] aGlobalIds Ordered global row IDs, one per contribution.
         * @param[in] aValues Values in the same order as aGlobalIds.
         * @param[in] aVectorIndex Zero-based destination RHS column.
         * @pre The destination column exists and aValues provides one value per ID.
         */
        void replace_global_values(
                const moris::Matrix< DDSMat >& aGlobalIds,
                const moris::Matrix< DDRMat >& aValues,
                const uint&                    aVectorIndex = 0 ) override;

        /**
         * @brief Replace entries using IDs in the active native Epetra row map.
         *
         * Unlike sum_into_global_values(), replacement does not translate MORIS
         * IDs into free-point IDs. Supply point-map IDs for a point-map vector.
         * Call vector_global_assembly() on all ranks to complete FE assembly.
         * @param[in] aGlobalIds Ordered global row IDs, one per contribution.
         * @param[in] aValues Values in the same order as aGlobalIds.
         * @note This overload replaces entries in RHS column 0 only.
         * @pre The destination column exists and aValues provides one value per ID.
         */
        void replace_global_values(
                const Vector< sint >& aGlobalIds,
                const Vector< real >& aValues ) override;

        /**
         * @brief Add element contributions using MORIS/application global row IDs.
         *
         * For a point-map vector, translate the IDs to free-point IDs before
         * insertion. FE assembly may buffer nonlocal contributions; insertion
         * itself does not replace the collective vector_global_assembly() call.
         * @param[in] aGlobalIds Ordered global row IDs, one per contribution.
         * @param[in] aValues Values in the same order as aGlobalIds.
         * @param[in] aVectorIndex Zero-based destination RHS column.
         * @pre The destination column exists and aValues provides one value per ID.
         */
        void sum_into_global_values(
                const moris::Matrix< DDSMat >& aGlobalIds,
                const moris::Matrix< DDRMat >& aValues,
                const uint&                    aVectorIndex = 0 ) override;

        /**
         * @brief Add element contributions using MORIS/application global row IDs.
         *
         * For a point-map vector, translate the IDs to free-point IDs before
         * insertion. FE assembly may buffer nonlocal contributions; insertion
         * itself does not replace the collective vector_global_assembly() call.
         * @param[in] aGlobalIds Ordered global row IDs, one per contribution.
         * @param[in] aValues Values in the same order as aGlobalIds.
         * @param[in] aVectorIndex Zero-based destination RHS column.
         * @pre The destination column exists and aValues provides one value per ID.
         */
        void sum_into_global_values(
                const Vector< sint >&          aGlobalIds,
                const moris::Matrix< DDRMat >& aValues,
                const uint&                    aVectorIndex = 0 ) override;

        /**
         * @brief Complete finite-element assembly and deliver buffered contributions to owners.
         * @note Collective on the vector communicator, including ranks with no inserted values.
         */
        void vector_global_assembly() override;

        /**
         * @brief Compute a weighted multivector update on matching distributed layouts.
         *
         * For matching maps, evaluates
         * \f$\mathrm{this}=aScaleA\,aVecA+aScaleThis\,\mathrm{this}\f$ for all columns.
         * @param[in] aScaleA Multiplier of the source in the matching-map update.
         * @param[in] aVecA Epetra source multivector with compatible RHS columns.
         * @param[in] aScaleThis Multiplier of this vector's existing entries.
         * @pre Use matching maps for a general weighted multivector update.
         * @note The legacy different-map fallback adds only column 0 and does not
         *       apply aScaleA. Use add_vector() for map-aware unscaled addition.
         */
        void vec_plus_vec(
                const moris::real& aScaleA,
                sol::Dist_Vector&  aVecA,
                const moris::real& aScaleThis ) override;

        /**
         * @brief Add a source through a target-compatible workspace using application DOF IDs.
         *
         * Clear the workspace, import the source into it, then add all imported
         * RHS columns using the matching-map update. This supports restricting a
         * full-field temporal adjoint carry to an active subsystem without changing
         * the source or interpreting its rows in the subsystem's local ordering.
         * @param[in] aSourceVec Source Epetra multivector whose relevant global IDs are imported.
         * @param[in,out] aWorkspace Scratch Epetra multivector, overwritten by the import.
         * @pre Workspace and destination have matching distributed/point layouts and
         *      compatible column counts; the source supplies the requested rows and columns.
         * @pre Workspace does not alias the source or destination. Keep imported map
         *      pairs compatible with the workspace's cached importer across calls.
         * @note When import requires communication, all participating ranks must call this method.
         */
        void add_vector(
                sol::Dist_Vector& aSourceVec,
                sol::Dist_Vector& aWorkspace ) override;

        /**
         * @brief Multiply native vector entries by a scalar.
         * @param[in] aValue Scaling factor.
         * @param[in] aVecIndex Zero scales every RHS column; a positive index selects only
         *                      that zero-based column. Index zero cannot select column 0 alone.
         * @pre A positive column index is less than the number of RHS columns.
         */
        void scale_vector(
                const moris::real& aValue,
                const moris::uint& aVecIndex = 0 ) override;

        /**
         * @brief Copy/import source values into this vector using the application maps.
         *
         * Matching maps use a direct multivector copy. Different maps use Epetra
         * Import with Insert mode, matching rows by global ID and retaining the
         * source values. The first different-map transfer creates a cached importer.
         * @param[in] aSourceVec Epetra source multivector with compatible column count.
         * @pre Current and subsequent different-map imports use a source/target map pair
         *      compatible with the cached importer; map changes do not rebuild it here.
         * @note Different-map transfers can communicate and require participation by
         *       all ranks in the import communicator. This operation does not sum values.
         */
        void import_local_to_global( sol::Dist_Vector& aSourceVec ) override;

        /**
         * @brief Set every locally stored entry in every RHS column to the same value.
         * @param[in] aValue Value assigned to each entry; no communication is performed.
         */
        void vec_put_scalar( const moris::real& aValue ) override;

        /**
         * @brief Fill every local RHS column using Epetra's random-number generator.
         */
        void random() override;

        /**
         * @brief Return the number of locally stored rows in each RHS column.
         * @return Local native row count; this is not the total across columns.
         */
        moris::sint vec_local_length() const override;

        /**
         * @brief Return the native map's global row count for each RHS column.
         * @return Global native row count, queried from existing Epetra metadata.
         */
        moris::sint vec_global_length() const override;

        /**
         * @brief Compute a global Euclidean norm for every RHS column.
         * @return Norms in RHS-column order, identical on participating ranks.
         * @note Collective reduction on the Epetra vector communicator.
         */
        Vector< moris::real > vec_norm2() override;

        /**
         * @brief Copy locally stored entries into caller-owned MORIS storage.
         *
         * No communication is performed and the destination has no alias to the
         * native values after the copy.
         * @param[out] LHSValues Matrix of size vec_local_length()-by-get_num_vectors(),
         *                       using native local row and RHS-column order.
         */
        void extract_copy( moris::Matrix< DDRMat >& LHSValues ) override;

        /**
         * @brief Copy locally stored entries into caller-owned MORIS storage.
         *
         * No communication is performed and the destination has no alias to the
         * native values after the copy.
         * @param[out] aVector Local values of the single RHS column.
         * @pre This vector has exactly one RHS column; use the matrix overload for multivectors.
         */
        void extract_copy( Vector< real >& aVector ) override;

        /**
         * @brief Copy selected locally present application-map rows from every RHS column.
         * @param[in] aNumIndices Number of row IDs to extract.
         * @param[in] aGlobalRows MORIS/application global IDs, with at least aNumIndices entries.
         * @param[in] aRowOffsets Unused compatibility argument; no row offset is applied.
         * @param[out] LHSValues One aNumIndices-by-1 matrix per RHS column, in requested row order.
         * @pre Every requested ID is locally present and the application-map local
         *      ordering is compatible with the selected vector layout. No communication occurs.
         */
        void extract_my_values(
                const moris::uint&                 aNumIndices,
                const moris::Matrix< DDSMat >&     aGlobalRows,
                const moris::uint&                 aRowOffsets,
                Vector< moris::Matrix< DDRMat > >& LHSValues ) override;

        /**
         * @brief Print the native multivector to standard output.
         * @note Invoke on all vector ranks for Epetra's distributed diagnostic output.
         */
        void print() const override;

        /**
         * @brief Write all RHS columns in EpetraExt Matrix Market format.
         * @param[in] aFilename Output path shared by the participating ranks.
         * @note Distributed file operation; call on all ranks in the vector communicator.
         */
        void save_vector_to_matrix_market_file( const char* aFilename ) override;

        /**
         * @brief Write all RHS columns using EpetraExt's Matlab-compatible format.
         * @param[in] aFilename Output path shared by the participating ranks.
         * @note Distributed file operation; call on all ranks in the vector communicator.
         */
        void save_vector_to_matlab_file( const char* aFilename ) override;

        /**
         * @brief Save the application map and native multivector to an HDF5 file.
         *
         * Writes the map under map-N, where N is the communicator process count,
         * and the multivector under LHS. These names are used by the reload path.
         * @param[in] aFilename Output HDF5 path shared by participating ranks.
         * @note Distributed file operation; call on all ranks in the map communicator.
         */
        void save_vector_to_HDF5( const char* aFilename ) override;

        /**
         * @brief Replace native vector storage with data read from an HDF5 group.
         *
         * Reads the map-N entry for the current process count. The registered MORIS
         * map is retained and must be consistent with the file's distribution.
         * Replaces the native vector, refreshes the value pointer and column count,
         * and invalidates previously returned native pointers and entry references.
         * @param[in] aFilename Input HDF5 path shared by participating ranks.
         * @param[in] aGroupName Multivector group to read; defaults to LHS.
         * @param[in] aVectorindex Zero loads all stored columns. A positive value selects
         *                         that zero-based stored column into a single-column vector.
         * @pre The file contains a compatible map for the current process count and
         *      layout, and any selected positive column index exists.
         * @note Distributed file operation; all ranks in the reading communicator participate.
         */
        void read_vector_from_HDF5(
                const char* aFilename,
                std::string aGroupName   = "LHS",
                sint        aVectorindex = 0 ) override;

        //----------------------------------------------------------------------------------------------

        /**
         * @brief Access the start of the native local column storage without copying.
         * @return Borrowed mutable pointer, with no ownership transfer or remote-row access.
         * @note Use the native Epetra layout for column addressing. The pointer becomes
         *       invalid when storage is replaced/reallocated or this vector is destroyed.
         */
        moris::real*
        get_values_pointer() override
        {
            return mValuesPtr;
        };

        //----------------------------------------------------------------------------------------------

        /**
         * @brief Compatibility hook for vector diagnostics; currently performs no checks.
         */
        void check_vector();
    };
}    // namespace moris
#endif /* SRC_DISTLINALG_VECTOREPETRA_HPP_ */
