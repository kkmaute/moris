/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Field_Discrete_Integration.cpp
 *
 */

#include "cl_GEN_Field_Discrete_Integration.hpp"

#include <functional>
#include <utility>
#include "cl_MTK_Field_Discrete.hpp"
#include "cl_GEN_Intersection_Node_Linear.hpp"
#include "cl_GEN_Basis_Node.hpp"
#include "cl_GEN_Derived_Node.hpp"
#include "cl_GEN_Node_Manager.hpp"
#include "fn_dot.hpp"
#include "fn_norm.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    Field_Discrete_Integration::Field_Discrete_Integration(
            const Vector< ADV >& aADVs,
            std::string          aName )
            : Field( aADVs, std::move( aName ) )
            , mMeshPair( nullptr, nullptr )    // FIXME
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    Field_Discrete_Integration::Field_Discrete_Integration(
            const Vector< sint >& aSharedADVIds,
            const mtk::Mesh_Pair& aMeshPair,
            std::string           aName )
            : Field( aSharedADVIds, std::move( aName ) )
            , mMeshPair( aMeshPair )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    real Field_Discrete_Integration::get_field_value(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return aNodeIndex == MORIS_INDEX_MAX ? std::numeric_limits< real >::quiet_NaN() : this->get_field_value( aNodeIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Field_Discrete_Integration::get_field_value(
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        // Return result
        return this->get_interpolated_field_value(
                aDerivedNode.get_locator_nodes(),
                aNodeManager );
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >& Field_Discrete_Integration::get_dfield_dadvs(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return this->get_dfield_dadvs( aNodeIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Field_Discrete_Integration::get_dfield_dadvs(
            Matrix< DDRMat >&   aSensitivities,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        this->append_interpolated_dfield_dadvs(
                aSensitivities,
                aDerivedNode.get_locator_nodes(),
                aNodeManager );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint > Field_Discrete_Integration::get_determining_adv_ids(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return this->get_determining_adv_ids( aNodeIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Field_Discrete_Integration::get_determining_adv_ids(
            Vector< sint >&     aDeterminingADVIDs,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        this->append_interpolated_determining_adv_ids(
                aDeterminingADVIDs,
                aDerivedNode.get_locator_nodes(),
                aNodeManager );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Field_Discrete_Integration::get_dfield_dcoordinates(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities )
    {
        MORIS_ERROR( false, "The spatial derivatives of a discrete field can only be evaluated at derived nodes." );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Field_Discrete_Integration::get_dfield_dcoordinates(
            Matrix< DDRMat >&   aSensitivities,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        // Trace this node back to the nodes that do not move with the design. The locators of a moving node are the two
        // ends of the edge it lies on, and either end may lie on another edge.
        Vector< Basis_Node >                                 tFixedNodes;
        std::function< void( const Vector< Basis_Node >& ) > tCollectFixedNodes = [ & ]( const Vector< Basis_Node >& aLocatorNodes ) {
            MORIS_ERROR( aLocatorNodes.size() == 2,
                    "The spatial derivatives of field %s at node %d need moving nodes to lie on edges, but there is one with %lu locators. "
                    "A discrete field cannot cut the edges of a Delaunay triangulation if its nodes move with the design.",
                    this->get_name().c_str(),
                    aDerivedNode.get_index(),
                    aLocatorNodes.size() );

            for ( const Basis_Node& iLocatorNode : aLocatorNodes )
            {
                if ( iLocatorNode.depends_on_advs() )
                {
                    tCollectFixedNodes( iLocatorNode.get_locator_nodes() );
                }
                else
                {
                    tFixedNodes.push_back( iLocatorNode );
                }
            }
        };
        tCollectFixedNodes( aDerivedNode.get_locator_nodes() );

        // Field value at a fixed node
        auto tGetFixedValue = [ & ]( const Basis_Node& aNode ) {
            return aNodeManager.is_background_node( aNode.get_index() )
                         ? this->get_field_value( aNode.get_index(), aNode.get_global_coordinates() )
                         : this->get_field_value( aNodeManager.get_derived_node( aNode.get_index() ), aNodeManager );
        };

        // All fixed nodes belong to the same uncut triangle or tetrahedron, in which the field is linear. Compute its
        // gradient within the line, plane or volume through the fixed nodes; the derived node cannot leave it. To do so,
        // build orthonormal directions one by one, and the slope of the field along each of them.
        const real                 tDependencyTolerance  = 1.0e-8;
        const Matrix< DDRMat >     tReferenceCoordinates = tFixedNodes( 0 ).get_global_coordinates();
        const real                 tReferenceValue       = tGetFixedValue( tFixedNodes( 0 ) );
        Vector< Matrix< DDRMat > > tDirections;
        Vector< real >             tSlopes;
        aSensitivities.fill( 0.0 );

        for ( uint iNode = 1; iNode < tFixedNodes.size(); iNode++ )
        {
            Matrix< DDRMat > tDirection = tFixedNodes( iNode ).get_global_coordinates() - tReferenceCoordinates;
            real             tSlope     = tGetFixedValue( tFixedNodes( iNode ) ) - tReferenceValue;
            const real       tLength    = norm( tDirection );

            // Remove the parts along the previous directions
            for ( uint iDirection = 0; iDirection < tDirections.size(); iDirection++ )
            {
                const real tProjection = dot( tDirections( iDirection ), tDirection );
                tDirection             = tDirection - tProjection * tDirections( iDirection );
                tSlope -= tProjection * tSlopes( iDirection );
            }

            // Skip repeated nodes and nodes that do not add a new direction
            const real tRemainingLength = norm( tDirection );
            if ( tRemainingLength <= tDependencyTolerance * tLength )
            {
                continue;
            }

            tDirections.push_back( tDirection / tRemainingLength );
            tSlopes.push_back( tSlope / tRemainingLength );

            for ( uint iDimension = 0; iDimension < tDirection.numel(); iDimension++ )
            {
                aSensitivities( iDimension ) += tSlopes.back() * tDirections.back()( iDimension );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint > Field_Discrete_Integration::get_determining_adv_ids( uint aNodeIndex )
    {
        return Field::get_determining_adv_ids( aNodeIndex, { {} } );
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< mtk::Field > Field_Discrete_Integration::get_mtk_field()
    {
        return this->create_mtk_field( mMeshPair );
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
