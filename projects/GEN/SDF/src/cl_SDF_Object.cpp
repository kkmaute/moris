/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_SDF_Object.cpp
 *
 */

#include "cl_SDF_Object.hpp"
#include "fn_MTK_Load_External_Surface_Mesh.hpp"

namespace moris::sdf
{
    //-------------------------------------------------------------------------------

    Object::Object( const std::string& aFilePath,
            real                       aIntersectionTolerance,
            const Vector< real >&      aOffsets,
            const Vector< real >&      aScale )
            : Object( mtk::load_external_surface_mesh( aFilePath, aOffsets, aScale ), aIntersectionTolerance )
    {
    }

    //-------------------------------------------------------------------------------

    Object::Object( const mtk::External_Surface_Mesh& aMesh, real aIntersectionTolerance )
            : mtk::Surface_Mesh( aMesh, aIntersectionTolerance )
    {
        const auto tDimension = this->get_spatial_dimension();

        // Distance evaluation and raycasting share the compacted vertex ordering.
        mVertices.resize( this->get_number_of_vertices() );
        for ( uint i = 0; i < mVertices.size(); ++i )
        {
            mVertices( i ) = std::make_shared< Facet_Vertex >( i, this->get_original_vertex_coordinates( i ) );
        }

        mFacets.resize( this->get_number_of_facets() );
        for ( uint i = 0; i < mFacets.size(); ++i )
        {
            const auto&                               tIndices = this->get_facets_vertex_indices( i );
            Vector< std::shared_ptr< Facet_Vertex > > tNodes( tDimension );
            for ( uint j = 0; j < tDimension; ++j )
            {
                tNodes( j ) = mVertices( tIndices( j ) );
            }

            if ( tDimension == 2 )
            {
                mFacets( i ) = std::make_shared< Line >( i, tNodes, aIntersectionTolerance );
            }
            else
            {
                mFacets( i ) = std::make_shared< Triangle >( i, tNodes, aIntersectionTolerance );
            }
        }
    }

    //-------------------------------------------------------------------------------

    Matrix< IndexMat >
    Object::get_nodes_connected_to_element_loc_inds( moris_index aElementIndex ) const
    {
        // get pointer to facet
        return mFacets( aElementIndex )->get_vertex_inds();
    }

    //-------------------------------------------------------------------------------


    //-------------------------------------------------------------------------------

    void
    Object::update_all_facets()
    {
        // update information about the facets (normal, center, etc.)
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->update_data();
        }
    }

    //-------------------------------------------------------------------------------

    real
    Object::get_facet_min_coord(
            uint aFacetIndex,
            uint aAxis )
    {
        return mFacets( aFacetIndex )->get_min_coord( aAxis );
    }

    //-------------------------------------------------------------------------------

    real
    Object::get_facet_max_coord(
            uint aFacetIndex,
            uint aAxis )

    {
        return mFacets( aFacetIndex )->get_max_coord( aAxis );
    }

    //-------------------------------------------------------------------------------

}    // namespace moris::sdf
