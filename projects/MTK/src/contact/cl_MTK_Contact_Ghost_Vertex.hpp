/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 */

#pragma once

#include <memory>
#include "cl_MTK_Vertex.hpp"
#include "cl_MTK_Vertex_Interpolation.hpp"

namespace moris::mtk
{
    // Stable storage for interpolation data imported before MSI creates its DOF maps.
    class Contact_Ghost_Interpolation : public Vertex_Interpolation
    {
      public:
        Matrix< IdMat >           mIds;
        Matrix< IdMat >           mOwners;
        Matrix< IndexMat >        mIndices;
        Matrix< IdMat >           get_ids() const override { return mIds; }
        Matrix< IdMat >           get_owners() const override { return mOwners; }
        Matrix< IndexMat >        get_indices() const override { return mIndices; }
        void                      set_weights( Matrix< DDRMat > const &aWeights ) override { mWeights = aWeights; }
        Matrix< DDRMat > const   *get_weights() const override { return &mWeights; }
        void                      set_coefficients( Vector< Vertex * > &aCoefficients ) override { mCoefficients = aCoefficients; }
        Vector< Vertex * >       &get_coefficients() override { return mCoefficients; }
        Vector< Vertex * > const &get_coefficients() const override { return mCoefficients; }
        uint                      get_number_of_coefficients() const override { return mIds.numel(); }
    };

    class Contact_Ghost_Vertex : public Vertex
    {
      public:
        moris_id                                                 mId    = gNoID;
        moris_index                                              mIndex = gNoIndex;
        moris_index                                              mOwner = gNoIndex;
        Matrix< DDRMat >                                         mCoords;
        Vector< std::unique_ptr< Contact_Ghost_Interpolation > > mInterpolations;
        moris_id                                                 get_id() const override { return mId; }
        moris_index                                              get_index() const override { return mIndex; }
        moris_index                                              get_owner() const override { return mOwner; }
        Matrix< DDRMat >                                         get_coords() const override { return mCoords; }
        bool                                                     has_interpolation( uint aMeshIndex ) override
        {
            return aMeshIndex < mInterpolations.size() && mInterpolations( aMeshIndex ) != nullptr;
        }
        Vertex_Interpolation *get_interpolation( uint aMeshIndex ) override
        {
            MORIS_ERROR( has_interpolation( aMeshIndex ), "Missing contact vertex interpolation" );
            return mInterpolations( aMeshIndex ).get();
        }
        Vertex_Interpolation const *get_interpolation( uint aMeshIndex ) const override
        {
            MORIS_ERROR( aMeshIndex < mInterpolations.size() && mInterpolations( aMeshIndex ), "Missing contact vertex interpolation" );
            return mInterpolations( aMeshIndex ).get();
        }
    };
}    // namespace moris::mtk
