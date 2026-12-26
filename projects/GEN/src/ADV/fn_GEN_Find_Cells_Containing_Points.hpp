/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_GEN_Find_Cells_Containing_Points.hpp
 *
 */

#pragma once

#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"

namespace moris::gen
{
    /**
     * Finds the first closed cell bounding box containing each point.
     * Bounds are 2 x dimension (minimum, maximum); points are dimension x count.
     * Returns local cell indices, or -1 for points outside all cells.
     * ArborX accelerates candidate selection when available. Containment is always
     * checked in double precision, with the lowest index winning boundary ties.
     */
    Vector< moris_index > find_cells_containing_points(
            const Vector< Matrix< DDRMat > >& aCellBounds,
            const Matrix< DDRMat >&           aPoints );
}    // namespace moris::gen
