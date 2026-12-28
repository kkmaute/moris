/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_SDF_Object.hpp
 *
 */

#pragma once

#include <cl_SDF_Facet_Vertex.hpp>
#include <string>

#include "cl_MTK_Surface_Mesh.hpp"

#include "moris_typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_SDF_Triangle.hpp"
#include "cl_SDF_Line.hpp"

namespace moris::sdf
{
    //-------------------------------------------------------------------------------
    class Object : public mtk::Surface_Mesh
    {
      protected:
        Vector< std::shared_ptr< Facet_Vertex > > mVertices = {};    // vertices of all facets, can be modified by ADVs
        Vector< std::shared_ptr< Facet > >        mFacets   = {};

      public:
        //-------------------------------------------------------------------------------

        Object( const std::string&           aFilePath,
                real                         aIntersectionTolerance = 1e-8,
                const moris::Vector< real >& aOffsets               = { 0, 0, 0 },
                const moris::Vector< real >& aScale                 = { 1.0, 1.0, 1.0 } );

        /** @brief Construct with an offset and scale using the default raycast tolerance. */
        Object( const std::string&    aFilePath,
                const Vector< real >& aOffsets,
                const Vector< real >& aScale = { 1.0, 1.0, 1.0 } );

        /** @brief Rotate the current coordinates about the origin. */
        void rotate( const Matrix< DDRMat >& aRotationMatrix );

        /** @brief Scale the current coordinates about the origin, one factor per axis. */
        void scale( const Vector< real >& aScaling );

        /** @brief Translate the current coordinates, one offset per axis. */
        void shift( const Vector< real >& aShift );

        /** @brief Restore the coordinates and spatial index established by construction. */
        void reset_coordinates();

        /** @brief Update the surface mesh and distance-evaluation facets together. */
        void set_all_displacements( const Matrix< DDRMat >& aDisplacements ) override;

        //-------------------------------------------------------------------------------


        Facet&
        get_facet( uint aFacetIndex )
        {
            MORIS_ASSERT( aFacetIndex < mFacets.size(), "SDF object facet index out of range: %u.", aFacetIndex );
            return *mFacets( aFacetIndex );
        }

        //-------------------------------------------------------------------------------

        real
        get_facet_min_coord(
                uint aFacetIndex,
                uint aAxis );

        //-------------------------------------------------------------------------------

        real
        get_facet_max_coord(
                uint aFacetIndex,
                uint aAxis );

        //-------------------------------------------------------------------------------
        // MTK
        //-------------------------------------------------------------------------------

        Matrix< IndexMat >
        get_nodes_connected_to_element_loc_inds( moris_index aElementIndex ) const;

        //-------------------------------------------------------------------------------

      protected:
        /**
         * Updates all member data for each facet of the object such as Hesse distance, normal, and center
         *
         */
        void
        update_all_facets();

      private:
        Object( const mtk::External_Surface_Mesh& aMesh, real aIntersectionTolerance );

        /** @brief Apply new coordinates while retaining the original reset reference. */
        void set_current_coordinates( const Matrix< DDRMat >& aCoordinates );
    };
    //-------------------------------------------------------------------------------
}    // namespace moris::sdf
