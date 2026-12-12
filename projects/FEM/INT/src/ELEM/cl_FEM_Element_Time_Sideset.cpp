/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_FEM_Element_Time_Sideset.cpp
 *
 */

#include <iostream>
// FEM/INT/src
#include "cl_FEM_Element_Time_Sideset.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_Set.hpp"
// FEM/MSI/src
#include "cl_MSI_Equation_Model.hpp"
#include "cl_MSI_Design_Variable_Interface.hpp"

namespace moris::fem
{

    //------------------------------------------------------------------------------

    void
    Element_Time_Sideset::add_adjoint_history(
            const Vector< Matrix< DDRMat > > &aAdjoint,
            Vector< Matrix< DDRMat > >       &aRHS )
    {
        // Evaluate the reverse history terms on the incoming face of this slab
        // and the outgoing face of the preceding slab, as in residual assembly.
        this->init_ig_geometry_interpolator();

        for ( uint iGP = 0; iGP < mSet->get_number_of_integration_points(); ++iGP )
        {
            // Both field managers must refer to the same spatial location when
            // their current and previous displacement coefficients are used.
            const Matrix< DDRMat > &tPoint = mSet->get_integration_points().get_column( iGP );

            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tPoint );

            const real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // The IWG applies the spatial weight when assembling a consumed
            // reverse contribution; the stored history carry remains unweighted.
            const real tWeight = mSet->get_integration_weights()( iGP ) * tDetJ;

            for ( const auto &tIWG : mSet->get_requested_IWGs() )
            {
                tIWG->reset_eval_flags();
                tIWG->add_adjoint_history( tWeight, mCellIndexInCluster, iGP, aAdjoint, aRHS );
            }
        }
    }

    //------------------------------------------------------------------------------

    Element_Time_Sideset::Element_Time_Sideset(
            mtk::Cell const   *aCell,
            Set               *aElementBlock,
            Cluster           *aCluster,
            moris::moris_index aCellIndexInCluster )
            : Element( aCell, aElementBlock, aCluster, aCellIndexInCluster )
    {
    }

    //------------------------------------------------------------------------------

    Element_Time_Sideset::~Element_Time_Sideset() {}

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::init_ig_geometry_interpolator()
    {
        // get geometry interpolator
        Geometry_Interpolator *tIGGI =
                mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator();
        Geometry_Interpolator *tPreviousIGGI =
                mSet->get_field_interpolator_manager_previous_time()->get_IG_geometry_interpolator();

        // get physical space and current and previous time coordinates for IG element
        Matrix< DDRMat > tIGPhysSpaceCoords = mLeaderCell->get_vertex_coords();
        Matrix< DDRMat > tIGPhysTimeCoords( 1, 1, mCluster->mInterpolationElement->get_time()( 0 ) );
        Matrix< DDRMat > tIGPhysPreviousTimeCoords( 1, 1, mCluster->mInterpolationElement->get_previous_time()( 1 ) );

        // get leader parametric space and current and previous time coordinates for IG element
        Matrix< DDRMat > tIGParamSpaceCoords =
                mCluster->get_primary_cell_local_coords_on_side_wrt_interp_cell( mCellIndexInCluster );
        Matrix< DDRMat > tIGParamTimeCoords( 1, 1, -1.0 );
        Matrix< DDRMat > tIGParamPreviousTimeCoords( 1, 1, 1.0 );

        // set physical space and current time coefficients for IG element GI
        tIGGI->set_space_coeff( tIGPhysSpaceCoords );
        tIGGI->set_time_coeff( tIGPhysTimeCoords );

        // set physical space and previous time coefficients for IG element GI
        tPreviousIGGI->set_space_coeff( tIGPhysSpaceCoords );
        tPreviousIGGI->set_time_coeff( tIGPhysPreviousTimeCoords );

        // set parametric space and current time coefficients for IG element GI
        tIGGI->set_space_param_coeff( tIGParamSpaceCoords );
        tIGGI->set_time_param_coeff( tIGParamTimeCoords );

        // set parametric space and previous time coefficients for IG element GI
        tPreviousIGGI->set_space_param_coeff( tIGParamSpaceCoords );
        tPreviousIGGI->set_time_param_coeff( tIGParamPreviousTimeCoords );
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::init_ig_geometry_interpolator(
            Matrix< DDSMat > &aGeoLocalAssembly )
    {
        // get geometry interpolator
        Geometry_Interpolator *tIGGI =
                mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator();
        Geometry_Interpolator *tPreviousIGGI =
                mSet->get_field_interpolator_manager_previous_time()->get_IG_geometry_interpolator();

        // get physical space and current and previous time coordinates for IG element
        Matrix< DDRMat > tIGPhysSpaceCoords = mLeaderCell->get_vertex_coords();
        Matrix< DDRMat > tIGPhysTimeCoords( 1, 1, mCluster->mInterpolationElement->get_time()( 0 ) );
        Matrix< DDRMat > tIGPhysPreviousTimeCoords( 1, 1, mCluster->mInterpolationElement->get_previous_time()( 1 ) );

        // get leader parametric space and current and previous time coordinates for IG element
        Matrix< DDRMat > tIGParamSpaceCoords =
                mCluster->get_primary_cell_local_coords_on_side_wrt_interp_cell( mCellIndexInCluster );
        Matrix< DDRMat > tIGParamTimeCoords( 1, 1, -1.0 );
        Matrix< DDRMat > tIGParamPreviousTimeCoords( 1, 1, 1.0 );

        // get the local cluster assembly indices
        if ( mSet->get_geo_pdv_assembly_flag() )
        {
            // get the vertices indices for IG element
            Matrix< IndexMat > tVertexIndices = mLeaderCell->get_vertex_inds();

            // get the requested geo pdv types
            Vector< enum gen::PDV_Type > tGeoPdvType;
            mSet->get_ig_unique_dv_types_for_set( tGeoPdvType );

            // get local assembly indices
            mSet->get_equation_model()->get_integration_xyz_pdv_assembly_indices(
                    tVertexIndices,
                    tGeoPdvType,
                    aGeoLocalAssembly );
        }

        // set physical space and current time coefficients for IG element GI
        tIGGI->set_space_coeff( tIGPhysSpaceCoords );
        tIGGI->set_time_coeff( tIGPhysTimeCoords );

        // set physical space and previous time coefficients for IG element GI
        tPreviousIGGI->set_space_coeff( tIGPhysSpaceCoords );
        tPreviousIGGI->set_time_coeff( tIGPhysPreviousTimeCoords );

        // set parametric space and current time coefficients for IG element GI
        tIGGI->set_space_param_coeff( tIGParamSpaceCoords );
        tIGGI->set_time_param_coeff( tIGParamTimeCoords );

        // set parametric space and previous time coefficients for IG element GI
        tPreviousIGGI->set_space_param_coeff( tIGParamSpaceCoords );
        tPreviousIGGI->set_time_param_coeff( tIGParamPreviousTimeCoords );
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_residual()
    {
        // get number of IWGs
        uint tNumIWGs = mSet->get_number_of_requested_IWGs();

        // check for active IWGs
        if ( tNumIWGs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        this->init_ig_geometry_interpolator();

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();
        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get integration point location in the reference surface
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IWGs
            for ( uint iIWG = 0; iIWG < tNumIWGs; iIWG++ )
            {
                // get requested IWG
                const std::shared_ptr< IWG > &tReqIWG =
                        mSet->get_requested_IWGs()( iIWG );

                // reset IWG
                tReqIWG->reset_eval_flags();

                // compute Jacobian at evaluation point
                tReqIWG->compute_residual( tWStar );

                // compute Jacobian at evaluation point
                // compute off-diagonal Jacobian for staggered solve
                ( this->*m_compute_jacobian )( tReqIWG, tWStar );
            }
        }
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_jacobian()
    {
        // get number of IWGs
        uint tNumIWGs = mSet->get_number_of_requested_IWGs();

        // check for active IWGs
        if ( tNumIWGs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        this->init_ig_geometry_interpolator();

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();
        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get local integration point location
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IWGs
            for ( uint iIWG = 0; iIWG < tNumIWGs; iIWG++ )
            {
                // get requested IWG
                const std::shared_ptr< IWG > &tReqIWG =
                        mSet->get_requested_IWGs()( iIWG );

                // reset IWG
                tReqIWG->reset_eval_flags();

                if ( mSet->mEquationModel->get_is_adjoint_off_diagonal_time_contribution() )
                {
                    tReqIWG->compute_jacobian_previous( tWStar );
                }
                else
                {
                    // compute Jacobian at evaluation point
                    ( this->*m_compute_jacobian )( tReqIWG, tWStar );
                }
            }
        }
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_jacobian_and_residual()
    {
        // get number of IWGs
        uint tNumIWGs = mSet->get_number_of_requested_IWGs();

        // check for active IWGs
        if ( tNumIWGs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        this->init_ig_geometry_interpolator();

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();

        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get local integration point location
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute integration point weight
            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IWGs
            for ( uint iIWG = 0; iIWG < tNumIWGs; iIWG++ )
            {
                // get requested IWG
                const std::shared_ptr< IWG > &tReqIWG =
                        mSet->get_requested_IWGs()( iIWG );

                // reset IWG
                tReqIWG->reset_eval_flags();

                if ( mSet->mEquationModel->is_forward_analysis() )
                {
                    // compute Jacobian at evaluation point
                    tReqIWG->compute_residual( tWStar );
                }

                // compute Jacobian at evaluation point
                ( this->*m_compute_jacobian )( tReqIWG, tWStar );
            }
        }
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_dRdp()
    {
        // get number of IWGs
        uint tNumIWGs = mSet->get_number_of_requested_IWGs();

        // check for active IWGs
        if ( tNumIWGs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        Matrix< DDSMat > tGeoLocalAssembly;
        this->init_ig_geometry_interpolator( tGeoLocalAssembly );

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();

        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get integration point location in the reference surface
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IWGs
            for ( uint iIWG = 0; iIWG < tNumIWGs; iIWG++ )
            {
                // get requested IWG
                const std::shared_ptr< IWG > &tReqIWG =
                        mSet->get_requested_IWGs()( iIWG );

                // reset IWG
                tReqIWG->reset_eval_flags();

                // compute dRdp at evaluation point
                Vector< Matrix< IndexMat > > tVertexIndices( 0 );
                ( this->*m_compute_dRdp )( tReqIWG, tWStar, tGeoLocalAssembly, tVertexIndices );
            }
        }
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_QI()
    {
        // get number of IQIs
        uint tNumIQIs = mSet->get_number_of_requested_IQIs();

        // check for active IQIs
        if ( tNumIQIs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        this->init_ig_geometry_interpolator();

        // FIXME create a cell of IQI values
        Vector< Matrix< DDRMat > > tQIValues( tNumIQIs );

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();

        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get the ith integration point in the IG param space
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IQIs
            for ( uint iIQI = 0; iIQI < tNumIQIs; iIQI++ )
            {
                // get requested IQI
                const std::shared_ptr< IQI > &tReqIQI =
                        mSet->get_requested_IQIs()( iIQI );

                // reset IQI
                tReqIQI->reset_eval_flags();

                // compute QI at evaluation point
                tReqIQI->compute_QI( tWStar );
            }
        }
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_dQIdu()
    {
        // get number of IQIs
        uint tNumIQIs = mSet->get_number_of_requested_IQIs();

        // check for active IQIs
        if ( tNumIQIs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        this->init_ig_geometry_interpolator();

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();

        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get the ith integration point in the IG param space
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IQIs
            for ( uint iIQI = 0; iIQI < tNumIQIs; iIQI++ )
            {
                // get requested IQI
                const std::shared_ptr< IQI > &tReqIQI =
                        mSet->get_requested_IQIs()( iIQI );

                // reset IQI
                tReqIQI->reset_eval_flags();

                // compute dQIdu at evaluation point
                ( this->*m_compute_dQIdu )( tReqIQI, tWStar );
            }
        }
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_dQIdp_explicit()
    {
        // get number of IWGs
        uint tNumIQIs = mSet->get_number_of_requested_IQIs();

        // check for active IQIs
        if ( tNumIQIs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        Matrix< DDSMat > tGeoLocalAssembly;
        this->init_ig_geometry_interpolator( tGeoLocalAssembly );

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();

        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get the ith integration point in the IG param space
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IQIs
            for ( uint iIQI = 0; iIQI < tNumIQIs; iIQI++ )
            {
                // get requested IQI
                const std::shared_ptr< IQI > &tReqIQI =
                        mSet->get_requested_IQIs()( iIQI );

                // reset IQI
                tReqIQI->reset_eval_flags();

                // compute dQIdp at evaluation point
                Vector< Matrix< IndexMat > > tVertexIndices( 0 );
                ( this->*m_compute_dQIdp )( tReqIQI, tWStar, tGeoLocalAssembly, tVertexIndices );
            }
        }
    }

    //------------------------------------------------------------------------------

    void Element_Time_Sideset::compute_dRdp_and_dQIdp()
    {
        // get number of IWGs
        uint tNumIWGs = mSet->get_number_of_requested_IWGs();

        // get number of IQIs
        uint tNumIQIs = mSet->get_number_of_requested_IQIs();

        // check for active IQIs
        if ( tNumIWGs == 0 && tNumIQIs == 0 )
        {
            return;
        }

        // set physical and parametric space and time coefficients for IG element
        Matrix< DDSMat > tGeoLocalAssembly;
        this->init_ig_geometry_interpolator( tGeoLocalAssembly );

        // loop over integration points
        uint tNumIntegPoints = mSet->get_number_of_integration_points();

        for ( uint iGP = 0; iGP < tNumIntegPoints; iGP++ )
        {
            // get integration point location in the reference surface
            const Matrix< DDRMat > &tLocalIntegPoint =
                    mSet->get_integration_points().get_column( iGP );

            // set evaluation point for interpolators (FIs and GIs)
            mSet->get_field_interpolator_manager()->set_space_time_from_local_IG_point( tLocalIntegPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tLocalIntegPoint );

            // compute detJ of integration domain
            real tDetJ = mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator()->det_J();

            // skip if detJ smaller than threshold
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            // compute integration point weight
            real tWStar = mSet->get_integration_weights()( iGP ) * tDetJ;

            // loop over the IWGs
            for ( uint iIWG = 0; iIWG < tNumIWGs; iIWG++ )
            {
                // get requested IWG
                const std::shared_ptr< IWG > &tReqIWG =
                        mSet->get_requested_IWGs()( iIWG );

                // reset IWG
                tReqIWG->reset_eval_flags();

                // compute dRdp at evaluation point
                Vector< Matrix< IndexMat > > tVertexIndices( 0 );
                ( this->*m_compute_dRdp )( tReqIWG, tWStar, tGeoLocalAssembly, tVertexIndices );
            }

            // loop over the IQIs
            for ( uint iIQI = 0; iIQI < tNumIQIs; iIQI++ )
            {
                // get requested IQI
                const std::shared_ptr< IQI > &tReqIQI =
                        mSet->get_requested_IQIs()( iIQI );

                // reset IWG
                tReqIQI->reset_eval_flags();

                // compute dQIdp at evaluation point
                Vector< Matrix< IndexMat > > tVertexIndices( 0 );
                ( this->*m_compute_dQIdp )( tReqIQI, tWStar, tGeoLocalAssembly, tVertexIndices );
            }
        }
    }

    //------------------------------------------------------------------------------

    real Element_Time_Sideset::compute_volume( mtk::Leader_Follower aIsLeader )
    {
        // set physical and parametric space and time coefficients for IG element
        this->init_ig_geometry_interpolator();

        // get number of integration points
        uint tNumOfIntegPoints = mSet->get_number_of_integration_points();

        // init volume
        real tVolume = 0;

        // get geometry interpolator
        Geometry_Interpolator *tIGGI =
                mSet->get_field_interpolator_manager()->get_IG_geometry_interpolator();

        // loop over integration points
        for ( uint iGP = 0; iGP < tNumOfIntegPoints; iGP++ )
        {
            // set integration point for geometry interpolator
            tIGGI->set_space_time( mSet->get_integration_points().get_column( iGP ) );

            // compute and add integration point contribution to volume
            tVolume += tIGGI->det_J() * mSet->get_integration_weights()( iGP );
        }

        // return the volume value
        return tVolume;
    }

    //------------------------------------------------------------------------------

    void
    Element_Time_Sideset::compute_quantity_of_interest_global( const uint /* aFemMeshIndex */ )
    {
        // A time-continuity set can supply inertia without any requested output.
        // Avoid changing its interpolation state when no global IQI is needed.
        const uint tNumIQIs = mSet->get_number_of_requested_global_IQIs_for_visualization();

        if ( tNumIQIs == 0 )
        {
            return;
        }

        // Assembly uses the incoming face. VIS instead samples the outgoing
        // trace while the previous manager retains the preceding outgoing face.
        this->init_ig_geometry_interpolator();

        auto *tManager  = mSet->get_field_interpolator_manager();
        auto *tGeometry = tManager->get_IG_geometry_interpolator();

        // Physical time is the slab end; +1 is its outgoing IP time coordinate.
        // A point in time keeps these quantities as spatial integrals rather
        // than integrating energy or momentum over the duration of the slab.
        tGeometry->set_time_coeff( Matrix< DDRMat >( 1, 1, mCluster->mInterpolationElement->get_time()( 1 ) ) );
        tGeometry->set_time_param_coeff( Matrix< DDRMat >( 1, 1, 1.0 ) );

        for ( uint tPointIndex = 0; tPointIndex < mSet->get_number_of_integration_points(); ++tPointIndex )
        {
            // Update both managers at this spatial quadrature point so history
            // callbacks can combine current and preceding slab coefficients.
            const Matrix< DDRMat > tPoint = mSet->get_integration_points().get_column( tPointIndex );
            tManager->set_space_time_from_local_IG_point( tPoint );
            mSet->get_field_interpolator_manager_previous_time()->set_space_time_from_local_IG_point( tPoint );

            // Use the same spatial Jacobian threshold as the other FEM elements.
            const real tDetJ = tGeometry->det_J();
            if ( tDetJ < Geometry_Interpolator::sDetJInvJacLowerLimit )
            {
                continue;
            }

            const real tWeight = mSet->get_integration_weights()( tPointIndex ) * tDetJ;

            for ( uint tIQIIndex = 0; tIQIIndex < tNumIQIs; ++tIQIIndex )
            {
                const auto       &tIQI         = mSet->get_requested_global_IQIs_for_visualization()( tIQIIndex );
                const moris_index tGlobalIndex = mSet->get_requested_global_IQIs_global_indices_for_visualization()( tIQIIndex );

                // Properties and constitutive responses must be evaluated at
                // this point, even when another IQI shares the same objects.
                tIQI->reset_eval_flags();

                Matrix< DDRMat > tValue( 1, 1, 0.0 );
                tIQI->compute_QI( tValue );

                // Accumulate this element's contribution. VIS performs the
                // parallel sum after the local sets have supplied their values.
                ( *mSet->mSetGlobalValues )( tGlobalIndex ) += tWeight * tValue( 0 );
            }
        }
    }

}    // namespace moris::fem
