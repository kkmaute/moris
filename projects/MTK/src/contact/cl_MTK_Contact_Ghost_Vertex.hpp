/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_Contact_Ghost_Vertex.hpp
 *
 */

#pragma once

#include "cl_MTK_Vertex.hpp"
#include "cl_MTK_Vertex_Interpolation.hpp"
#include "cl_Matrix.hpp"
#include "fn_assert.hpp"
#include "cl_Vector.hpp"

#include <memory>

namespace moris::mtk
{
    /** @brief Interpolation data (T-matrix) of a vertex that was imported from another rank. */
    class Contact_Ghost_Interpolation : public Vertex_Interpolation
    {
      public:
        Matrix< IdMat >    mIds;
        Matrix< IdMat >    mOwners;
        Matrix< IndexMat > mIndices;

        Matrix< IdMat > get_ids() const override { return mIds; }

        Matrix< IdMat > get_owners() const override { return mOwners; }

        Matrix< IndexMat > get_indices() const override { return mIndices; }

        void set_weights( Matrix< DDRMat > const &aWeights ) override { mWeights = aWeights; }

        Matrix< DDRMat > const *get_weights() const override { return &mWeights; }

        void set_coefficients( Vector< Vertex * > &aCoefficients ) override { mCoefficients = aCoefficients; }

        Vector< Vertex * > &get_coefficients() override { return mCoefficients; }

        Vector< Vertex * > const &get_coefficients() const override { return mCoefficients; }

        uint get_number_of_coefficients() const override { return mIds.numel(); }
    };

    //----------------------------------------------------------------------------------------------------

    /**
     * @brief Vertex on the contact interface that belongs to another rank.
     *
     * The interpolation mesh owns the imported interpolation vertices and sets their data during the
     * import. The other vertices of a stand-in cluster are not part of the mesh and have no index.
     */
    class Contact_Ghost_Vertex : public Vertex
    {
      public:
        moris_id         mId    = gNoID;
        moris_index      mIndex = gNoIndex;
        moris_index      mOwner = gNoIndex;
        Matrix< DDRMat > mCoords;

        // one entry per discretization; null if the vertex has no interpolation there
        Vector< std::unique_ptr< Contact_Ghost_Interpolation > > mInterpolations;

        moris_id get_id() const override { return mId; }

        moris_index get_index() const override
        {
            MORIS_ASSERT( mIndex != gNoIndex, "The vertex is not part of the mesh of this rank." );
            return mIndex;
        }

        moris_index get_owner() const override { return mOwner; }

        Matrix< DDRMat > get_coords() const override { return mCoords; }

        bool has_interpolation( uint aMeshIndex ) override
        {
            return aMeshIndex < mInterpolations.size() && mInterpolations( aMeshIndex ) != nullptr;
        }

        Vertex_Interpolation *get_interpolation( uint aMeshIndex ) override
        {
            MORIS_ERROR( this->has_interpolation( aMeshIndex ), "Missing interpolation of an imported contact vertex." );
            return mInterpolations( aMeshIndex ).get();
        }

        Vertex_Interpolation const *get_interpolation( uint aMeshIndex ) const override
        {
            MORIS_ERROR( aMeshIndex < mInterpolations.size() && mInterpolations( aMeshIndex ) != nullptr,
                    "Missing interpolation of an imported contact vertex." );
            return mInterpolations( aMeshIndex ).get();
        }
    };
}    // namespace moris::mtk
