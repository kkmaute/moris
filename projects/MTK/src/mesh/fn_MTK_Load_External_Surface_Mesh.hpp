/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_MTK_Load_External_Surface_Mesh.hpp
 *
 */

#pragma once

#include <string>

#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"
#include "linalg_typedefs.hpp"

namespace moris::mtk
{
    /** @brief Surface geometry with vertex coordinates stored by column and zero-based facet indices. */
    struct External_Surface_Mesh
    {
        Matrix< DDRMat >                mCoordinates;
        Vector< Vector< moris_index > > mFacets;
    };

    /**
     * @brief Read a 2D or 3D OBJ or an ASCII STL and apply coordinate-wise scale and offset.
     * @param[in] aFilePath Geometry file with line facets in 2D or triangular facets in 3D.
     * @param[in] aOffsets Offset for each coordinate.
     * @param[in] aScale Scale for each coordinate, applied before the offset.
     */
    External_Surface_Mesh load_external_surface_mesh(
            const std::string&    aFilePath,
            const Vector< real >& aOffsets,
            const Vector< real >& aScale );
}    // namespace moris::mtk
