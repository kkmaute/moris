/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 */
#ifndef MORIS_MSI_DOF_DEPENDENCY_HPP_
#define MORIS_MSI_DOF_DEPENDENCY_HPP_

#include "cl_Vector.hpp"
#include "cl_MSI_Dof_Type_Enums.hpp"

namespace moris::fem
{
    class Node_Base;
}
namespace moris::MSI
{
    // A node/type dependency needed for data access, without an assembly object.
    // The mesh/model owns the node; MSI only borrows it during registration.
    struct Dof_Dependency
    {
        fem::Node_Base    *mNode = nullptr;
        Vector< Dof_Type > mDofTypes;
    };
}    // namespace moris::MSI
#endif
