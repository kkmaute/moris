/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_MTK_Nonconformal_Side_Set.hpp
 *
 */
#ifndef MORIS_CL_MTK_NONCONFORMAL_SIDE_SET_HPP
#define MORIS_CL_MTK_NONCONFORMAL_SIDE_SET_HPP

#include "cl_MTK_Double_Side_Set.hpp"
#include "cl_MTK_Integration_Rule.hpp"
#include "cl_MTK_Nonconformal_Side_Cluster.hpp"

namespace moris::mtk
{
    class Nonconformal_Side_Set : public Double_Side_Set
    {
      public:
        Nonconformal_Side_Set(
                std::string const               &aName,
                Vector< Cluster const * > const &aClusters,
                Matrix< IndexMat > const        &aColors,
                uint const                      &aSpatialDim )
                : Double_Side_Set( aName, aClusters, aColors, aSpatialDim )
        {
            mSetType = SetType::NONCONFORMAL_SIDESET;
        };

        /**
         * @brief Take over the cell types and interpolation orders of the source side set.
         * A contact set without any mapped point has no clusters to determine them from, but later remaps need them.
         */
        void set_interpolation_info_from_source( Set const &aSource )
        {
            if ( aSource.get_interpolation_cell_geometry_type() != Geometry_Type::UNDEFINED )
            {
                this->set_interpolation_cell_geometry_type( aSource.get_interpolation_cell_geometry_type() );
            }
            if ( aSource.get_integration_cell_geometry_type() != Geometry_Type::UNDEFINED )
            {
                this->set_integration_cell_geometry_type( aSource.get_integration_cell_geometry_type() );
            }
            if ( aSource.get_interpolation_cell_interpolation_order() != Interpolation_Order::UNDEFINED )
            {
                this->set_interpolation_cell_interpolation_order( aSource.get_interpolation_cell_interpolation_order() );
            }
            if ( aSource.get_integration_cell_interpolation_order() != Interpolation_Order::UNDEFINED )
            {
                this->set_integration_cell_interpolation_order( aSource.get_integration_cell_interpolation_order() );
            }
        }
    };
}    // namespace moris::mtk

#endif    // MORIS_CL_MTK_NONCONFORMAL_SIDE_SET_HPP
