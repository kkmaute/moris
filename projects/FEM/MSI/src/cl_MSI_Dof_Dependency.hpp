/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MSI_Dof_Dependency.hpp
 *
 */

#ifndef SRC_FEM_CL_MSI_DOF_DEPENDENCY_HPP_
#define SRC_FEM_CL_MSI_DOF_DEPENDENCY_HPP_

#include "cl_MSI_Dof_Type_Enums.hpp"
#include "cl_Vector.hpp"

namespace moris::fem
{
    class Node_Base;
}

namespace moris::MSI
{
    /**
     * @brief Degrees of freedom of a node that a rank needs although none of its equation objects may use them.
     * The equation model owns the node.
     */
    struct Dof_Dependency
    {
        fem::Node_Base    *mNode = nullptr;
        Vector< Dof_Type > mDofTypes;
    };
}    // namespace moris::MSI

#endif /* SRC_FEM_CL_MSI_DOF_DEPENDENCY_HPP_ */
