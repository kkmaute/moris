/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 */

#ifndef PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SUPPLY_HPP_
#define PROJECTS_MTK_SRC_CONTACT_CL_MTK_STANDIN_SUPPLY_HPP_

#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"

namespace moris::mtk
{
    class Side_Set;
    class Surface_Mesh;

    /* data bundle shipped from an owner rank to the requesting rank for one
     * foreign (mesh, cell) candidate found by the distributed query */
    struct Standin_Bundle
    {
        moris_index mOwnerRank          = gNoIndex;
        moris_index mRequesterRank      = gNoIndex;
        moris_index mMeshIndex          = gNoIndex;
        moris_index mOwnerCellIndex     = gNoIndex;    // index on mOwnerRank, not an MPI-global ID
        moris_id    mPrimaryCellId      = gNoID;
        moris_id    mIpCellId           = gNoID;
        moris_index mSideOrdinal        = gNoIndex;
        moris_index mIpCellIndex        = gNoIndex;
        int         mGeomType           = -1;    // enum Geometry_Type of interpolation cell
        int         mPrimGeomType       = -1;    // enum Geometry_Type of primary (surface) cell
        int         mInterpOrder        = -1;    // enum Interpolation_Order of interpolation cell
        uint        mDim                = 0;
        uint        mNumCellVerts       = 0;
        uint        mNumFacetVerts      = 0;
        uint        mNumIpVerts         = 0;
        uint        mDispRows           = 0;
        uint        mDispCols           = 0;
        real        mClusterCellMeasure = 0.0;
        real        mClusterSideMeasure = 0.0;

        Vector< real > mCellConn;            // cell vertex global ids (nv)
        Vector< real > mCellCoords;          // dim x nv, column = vertex (mirrors get_vertex_coordinates_of_cell)
        Vector< real > mFacetLocalCoords;    // nv x dim, rows = nodes (mirrors get_cell_local_coords_on_side_wrt_interp_cell)
        Vector< real > mFacetCoords;
        Vector< real > mIpVertexIds;
        Vector< real > mIpVertexCoords;     // dim x np, column = vertex
        Vector< real > mIpDisplacements;    // dispRows x dispCols, row-major

        Vector< real >
        pack() const;

        static Standin_Bundle
        unpack( Vector< real > const &aBuffer, size_t &aPos );
    };

    class Contact_Standin_Supply
    {
      public:
        // Collective request/response keyed by owner, mesh and owner-local cell index.
        // Every rank must call (possibly with an empty request vector).
        static Vector< Standin_Bundle >
        exchange(
                Vector< Standin_Bundle > const   &aRequests,
                Vector< Side_Set const * > const &aSideSets,
                Vector< Surface_Mesh > const     &aSurfaceMeshes );

        // Owner side: build one bundle per request from local side sets + surface meshes.
        // Requests that cannot be resolved locally are omitted from the response.
        static Vector< Standin_Bundle >
        build_bundles(
                Vector< Standin_Bundle > const   &aRequests,
                Vector< Side_Set const * > const &aSideSets,
                Vector< Surface_Mesh > const     &aSurfaceMeshes );
    };
}    // namespace moris::mtk

#endif
