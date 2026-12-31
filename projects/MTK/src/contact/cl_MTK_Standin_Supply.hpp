/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_Standin_Supply.hpp
 *
 */

#ifndef PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SUPPLY_HPP_
#define PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SUPPLY_HPP_

#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"

namespace moris::mtk
{
    class Integration_Surface_Mesh;

    /**
     * @brief Data of one surface facet that its owning rank sends to a rank that needs it for contact.
     *
     * A facet is identified by the owning rank, the index of the surface mesh, and the facet index in
     * the owner's surface mesh. Surface meshes are created once, so this key stays valid for all remaps.
     */
    struct Standin_Bundle
    {
        moris_index mOwnerRank          = gNoIndex;
        moris_index mRequesterRank      = gNoIndex;
        moris_index mMeshIndex          = gNoIndex;
        moris_index mOwnerFacetIndex    = gNoIndex;    // index in the owner's surface mesh, not an MPI-global ID
        moris_id    mPrimaryCellId      = gNoID;
        moris_id    mIpCellId           = gNoID;
        moris_index mSideOrdinal        = gNoIndex;
        sint        mPrimaryGeometry    = -1;    // enum Geometry_Type of the integration cell
        sint        mIpGeometry         = -1;    // enum Geometry_Type of the interpolation cell
        sint        mIpOrder            = -1;    // enum Interpolation_Order of the interpolation cell
        uint        mDim                = 0;
        uint        mNumCellVertices    = 0;
        uint        mNumFacetVertices   = 0;
        uint        mNumIpVertices      = 0;
        uint        mDisplacementRows   = 0;
        uint        mDisplacementCols   = 0;
        real        mClusterCellMeasure = 0.0;    // measures of the owner's complete cluster
        real        mClusterSideMeasure = 0.0;

        Vector< real > mCellVertexIds;       // global ids of the integration cell vertices
        Vector< real > mCellCoords;          // reference coordinates, vertex by vertex
        Vector< real > mFacetLocalCoords;    // facet vertices in the parameter space of the interpolation cell, vertex by vertex
        Vector< real > mFacetCoords;         // deformed facet coordinates, vertex by vertex
        Vector< real > mIpVertexIds;         // global ids of the interpolation cell vertices
        Vector< real > mIpVertexCoords;      // reference coordinates, vertex by vertex
        Vector< real > mIpDisplacements;     // nodal displacements of the interpolation cell, row by row

        /** @brief Serialize the bundle; integers are stored as exactly representable reals. */
        Vector< real > pack() const;

        /** @brief Read one bundle from the buffer, starting at and advancing aPosition. */
        static Standin_Bundle unpack( Vector< real > const &aBuffer, size_t &aPosition );
    };

    /** @brief Supplies facet data across ranks for the distributed contact search. */
    class Contact_Standin_Supply
    {
      public:
        /**
         * @brief Request facets from their owners and return the received bundles.
         *
         * Collective: every rank has to call this function, possibly without requests. Only the owner
         * rank, requester rank, mesh index, and facet index of a request are used.
         */
        static Vector< Standin_Bundle > exchange(
                Vector< Standin_Bundle > const           &aRequests,
                Vector< Integration_Surface_Mesh > const &aSurfaceMeshes );

        /** @brief Build the bundle of a facet owned by this rank; the request has to identify a local facet. */
        static Standin_Bundle build_bundle(
                Standin_Bundle const                     &aRequest,
                Vector< Integration_Surface_Mesh > const &aSurfaceMeshes );
    };
}    // namespace moris::mtk

#endif
