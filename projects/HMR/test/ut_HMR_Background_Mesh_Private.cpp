/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_HMR_Background_Mesh_Private.cpp
 *
 */

#include <catch.hpp>
#include <algorithm>
#include <mpi.h>
#include <memory>
#include <map>
#include <utility>
#include <vector>
#include <unordered_map>

#include "cl_Communication_Manager.hpp"    //COM/src
#include "cl_Communication_Tools.hpp"      //COM/src
#include "moris_typedefs.hpp"              //COR/src
#include "cl_Map.hpp"                      //CNT/srcf
#include "cl_Matrix.hpp"                   //LINALG/src
#include "linalg_typedefs.hpp"
#define protected public
#define private public
#include "cl_HMR_Parameters.hpp"            //HMR/src
#include "cl_HMR_Background_Element.hpp"    //HMR/src
#include "cl_HMR_Background_Mesh.hpp"       //HMR/src
#include "cl_HMR_Factory.hpp"               //HMR/src
#undef protected
#undef private

#include "cl_HMR.hpp"
#include "cl_HMR_Database.hpp"
#include "cl_HMR_Facet.hpp"
#include "cl_HMR_Element.hpp"
#include "cl_HMR_Lagrange_Mesh_Base.hpp"

namespace moris::hmr
{
    namespace
    {
        // Ownership is local to each MPI copy, including aura and padding cells.
        // Shared facet pointers must have exactly one element responsible for deletion.
        template< uint N >
        void
        check_background_facet_ownership( Background_Mesh_Base& aMesh )
        {
            Vector< Background_Element_Base* > tElements;
            aMesh.collect_all_elements( tElements );

            std::unordered_map< Background_Facet*, uint > tOwnerCounts;

            for ( Background_Element_Base* tBaseElement : tElements )
            {
                auto* tElement = static_cast< Background_Element< N >* >( tBaseElement );

                for ( uint f = 0; f < 2 * N; ++f )
                {
                    Background_Facet* tFacet = tElement->get_facet( f );
                    // Report local failures without skipping later MPI collectives.
                    CHECK( tFacet != nullptr );
                    if ( tFacet != nullptr )
                    {
                        tOwnerCounts[ tFacet ] += tElement->mFacetOwnFlags.test( f ) ? 1 : 0;
                    }
                }
            }

            CHECK( !tOwnerCounts.empty() );

            for ( const auto& tEntry : tOwnerCounts )
            {
                CHECK( tEntry.second == 1 );
            }
        }

        bool
        facet_touches_owned_cell( Facet& aFacet )
        {
            Element* tFollower = aFacet.get_hmr_follower();
            return aFacet.is_active() && ( aFacet.get_hmr_leader()->get_owner() == par_rank() || ( tFollower != nullptr && tFollower->get_owner() == par_rank() ) );
        }

        void
        check_lagrange_facet_ids( Database& aDatabase )
        {
            for ( uint m = 0; m < 2; ++m )
            {
                auto*      tMesh        = aDatabase.get_lagrange_mesh_by_index( m );
                const uint tNumVertices = tMesh->get_facet( 0 )->get_number_of_vertices();
                uint       tActiveCount = 0;
                for ( uint f = 0; f < tMesh->get_number_of_facets(); ++f )
                {
                    Facet* tFacet = tMesh->get_facet( f );
                    if ( facet_touches_owned_cell( *tFacet ) )
                    {
                        CHECK( tFacet->get_id() > 0 );
                        ++tActiveCount;
                    }
                }

                // Aura-only nodes need not have global IDs when numbered aura is
                // disabled. Check physical facets touching an owned cell, using
                // sorted global vertex IDs independently of local orientation.
                Matrix< DDLUMat > tRecords( tNumVertices + 2, tActiveCount );
                uint              tColumn = 0;
                for ( uint f = 0; f < tMesh->get_number_of_facets(); ++f )
                {
                    Facet* tFacet = tMesh->get_facet( f );
                    if ( !facet_touches_owned_cell( *tFacet ) )
                    {
                        continue;
                    }

                    Matrix< IdMat > tVertexIds = tFacet->get_vertex_ids();
                    std::sort( tVertexIds.data(), tVertexIds.data() + tVertexIds.numel() );
                    tRecords( 0, tColumn ) = tFacet->get_id();
                    tRecords( 1, tColumn ) = tFacet->get_owner();
                    for ( uint v = 0; v < tNumVertices; ++v )
                    {
                        tRecords( v + 2, tColumn ) = tVertexIds( v );
                    }
                    ++tColumn;
                }

                // Every active copy must agree on its ID and owner, and distinct
                // physical facets must not silently share an ID.
                Vector< Matrix< DDLUMat > > tAllRecords;
                gatherv_mats( tRecords, tAllRecords );
                if ( par_rank() == 0 )
                {
                    using Key          = std::vector< luint >;
                    using Id_And_Owner = std::pair< luint, luint >;
                    std::map< Key, Id_And_Owner > tIdsAndOwners;
                    std::map< luint, Key >        tKeysById;
                    for ( const auto& tRankRecords : tAllRecords )
                    {
                        for ( uint f = 0; f < tRankRecords.n_cols(); ++f )
                        {
                            Key tKey( tNumVertices );
                            for ( uint v = 0; v < tNumVertices; ++v )
                            {
                                tKey[ v ] = tRankRecords( v + 2, f );
                            }
                            const Id_And_Owner tIdAndOwner( tRankRecords( 0, f ), tRankRecords( 1, f ) );
                            const auto         tEntry = tIdsAndOwners.emplace( tKey, tIdAndOwner );
                            CHECK( tEntry.first->second == tIdAndOwner );
                            const auto tIdEntry = tKeysById.emplace( tIdAndOwner.first, tKey );
                            CHECK( tIdEntry.first->second == tKey );
                        }
                    }
                }
            }
        }

        template< uint N >
        void
        exercise_background_facet_ownership()
        {
            Parameters tParameters;

            // Keep both quadratic aura layers inside each neighboring partition,
            // with an interior cell left for consistent facet-ID synchronization.
            int tProcDims[ N ] = {};
            REQUIRE( MPI_Dims_create( par_size(), N, tProcDims ) == MPI_SUCCESS );
            Vector< uint > tElementCounts( N );
            for ( uint k = 0; k < N; ++k )
            {
                tElementCounts( k ) = 5u * tProcDims[ k ];
            }
            tParameters.set_number_of_elements_per_dimension( tElementCounts );

            if ( N == 2 )
            {
                tParameters.set_domain_dimensions( 1.0, 1.0 );
            }
            else
            {
                tParameters.set_domain_dimensions( 1.0, 1.0, 1.0 );
            }

            tParameters.set_refinement_buffer( 0 );
            tParameters.set_staircase_buffer( 0 );

            SECTION( "Repeated background facet creation" )
            {
                Factory                                 tFactory( &tParameters );
                std::unique_ptr< Background_Mesh_Base > tMesh( tFactory.create_background_mesh() );

                // Reuse the same facets several times; their deletion owner must survive.
                for ( uint tPass = 0; tPass < 3; ++tPass )
                {
                    tMesh->create_facets();
                    check_background_facet_ownership< N >( *tMesh );
                }
            }

            SECTION( "Delete and recreate shared facets" )
            {
                Factory                                 tFactory( &tParameters );
                std::unique_ptr< Background_Mesh_Base > tMesh( tFactory.create_background_mesh() );

                tMesh->create_facets();
                tMesh->delete_faces();

                Vector< Background_Element_Base* > tElements;
                tMesh->collect_all_elements( tElements );
                for ( auto* tElement : tElements )
                {
                    for ( uint f = 0; f < 2 * N; ++f )
                    {
                        CHECK( tElement->get_facet( f ) == nullptr );
                    }
                }

                tMesh->create_facets();
                check_background_facet_ownership< N >( *tMesh );
            }

            SECTION( "Multiple output meshes and refinement after reset" )
            {
                // Both interpolation orders share one background pattern, so a
                // single finalization visits the same background facets twice.
                tParameters.set_lagrange_orders( { 1, 2 } );
                tParameters.set_lagrange_patterns( { 0, 0 } );
                tParameters.set_bspline_orders( { 1 } );
                tParameters.set_bspline_patterns( { 0 } );
                tParameters.set_lagrange_to_bspline_mesh( { { 0 }, { 0 } } );
                tParameters.set_output_meshes( { { 0, 1 } } );
                tParameters.set_create_side_sets( true );

                HMR tHMR( tParameters );
                tHMR.perform_initial_refinement();
                tHMR.finalize();

                Background_Mesh_Base* tBackgroundMesh = tHMR.get_database()->get_background_mesh();
                check_background_facet_ownership< N >( *tBackgroundMesh );
                check_lagrange_facet_ids( *tHMR.get_database() );

                // Reset retains the background hierarchy. Refine on every rank
                // to exercise ownership of reused coarse facets and new child facets.
                auto* tFirst  = tBackgroundMesh->get_element( 0 );
                auto* tSecond = tFirst->get_neighbor( 1 );
                REQUIRE( min_all( static_cast< uint >( tSecond != nullptr && tSecond->get_owner() == par_rank() ) ) == 1 );

                tHMR.reset_HMR();
                tFirst->put_on_refinement_queue();
                tHMR.perform_refinement( 0 );
                tHMR.update_refinement_pattern( 0 );
                tHMR.finalize();

                CHECK( tBackgroundMesh->get_max_level() > 0 );
                check_background_facet_ownership< N >( *tBackgroundMesh );
                check_lagrange_facet_ids( *tHMR.get_database() );

                // Refining the adjacent coarse cell turns existing child
                // boundary facets into shared interior facets.
                tHMR.reset_HMR();
                tFirst->put_on_refinement_queue();
                tSecond->put_on_refinement_queue();
                tHMR.perform_refinement( 0 );
                tHMR.update_refinement_pattern( 0 );
                tHMR.finalize();

                uint tSharedFaces = 0;
                for ( uint c = 0; c < ( 1u << N ); ++c )
                {
                    auto* tChild    = tFirst->get_child( c );
                    auto* tNeighbor = tChild->get_neighbor( 1 );
                    if ( tNeighbor == nullptr || tNeighbor->get_level() != tChild->get_level() || tNeighbor->get_parent() != tSecond )
                    {
                        continue;
                    }

                    ++tSharedFaces;
                    auto* tFacet = tChild->get_facet( 1 );
                    CHECK( tFacet == tNeighbor->get_facet( 3 ) );
                    CHECK( tFacet != nullptr );
                    if ( tFacet != nullptr )
                    {
                        CHECK( ( ( tFacet->get_leader() == tChild && tFacet->get_follower() == tNeighbor )
                                 || ( tFacet->get_leader() == tNeighbor && tFacet->get_follower() == tChild ) ) );
                    }

                    for ( uint m = 0; m < 2; ++m )
                    {
                        auto* tMesh  = tHMR.get_database()->get_lagrange_mesh_by_index( m );
                        auto* tLeft  = tMesh->get_element_by_memory_index( tChild->get_memory_index() );
                        auto* tRight = tMesh->get_element_by_memory_index( tNeighbor->get_memory_index() );
                        CHECK( tLeft->get_hmr_facet( 1 ) != nullptr );
                        CHECK( tLeft->get_hmr_facet( 1 ) == tRight->get_hmr_facet( 3 ) );
                    }
                }
                CHECK( tSharedFaces == ( 1u << ( N - 1 ) ) );
                check_background_facet_ownership< N >( *tBackgroundMesh );
                check_lagrange_facet_ids( *tHMR.get_database() );
            }
        }
    }    // namespace

    // Check local ownership of shared 2D edges through repeated construction and
    // the output/reset/refinement workflow, including distributed mesh copies.
    TEST_CASE( "HMR background facet ownership 2D", "[hmr][hmr-facet-ownership]" )
    {
        exercise_background_facet_ownership< 2 >();
    }

    // Exercise the same lifecycle for 3D faces; the HMR output workflow also
    // builds edges, so destruction verifies coexistence of both entity types.
    TEST_CASE( "HMR background facet ownership 3D", "[hmr][hmr-facet-ownership]" )
    {
        exercise_background_facet_ownership< 3 >();
    }

    TEST_CASE( "HMR_Background_Mesh_Private", "[moris],[mesh],[hmr][Background_Mesh_private]" )
    {

        //-------------------------------------------------------------------------------
        if ( par_size() == 1 || par_size() == 2 || par_size() == 4 )
        {
            //-------------------------------------------------------------------------------

            SECTION( "Background mesh 2D: test calc_child_index() function" )
            {
                // create settings object
                auto tParameters = new Parameters;

                // set number of elements
                tParameters->set_number_of_elements_per_dimension( 6, 4 );

                // set buffer sizes to zero
                tParameters->set_refinement_buffer( 0 );
                tParameters->set_staircase_buffer( 0 );

                tParameters->set_lagrange_orders( { 2 } );
                tParameters->set_lagrange_patterns( { 0 } );

                // deactivate truncation
                tParameters->set_bspline_truncation( false );

                // create factory
                Factory tFactory( tParameters );

                // create background mesh object
                Background_Mesh_Base* tBackgroundMesh = tFactory.create_background_mesh();

                // update element table
                tBackgroundMesh->collect_active_elements();

                // create alternating pedigree path
                Matrix< DDUMat > tInputTree( gMaxNumberOfLevels - 1, 1 );
                uint tChildIndex = 0;
                for ( uint l = 0; l < gMaxNumberOfLevels - 1; ++l )
                {
                    tInputTree( l ) = tChildIndex++;
                    if ( tChildIndex == 4 )
                    {
                        tChildIndex = 0;
                    }
                }

                // get first active element on proc
                Background_Element_Base* tElement = tBackgroundMesh->get_element( 0 );

                // refine element up to max possible level
                for ( uint l = 0; l < gMaxNumberOfLevels - 1; ++l )
                {
                    // call refinement procedure
                    tBackgroundMesh->refine_element( tElement, false );

                    // get child of element
                    tElement = tElement->get_child( tInputTree( l ) );

                    // get ij position of element
                    const luint* tIJ = tElement->get_ijk();

                    // calculate child index
                    tChildIndex = tBackgroundMesh->calc_child_index( tIJ[ 0 ], tIJ[ 1 ] );

                    // make sure that index is correct
                    REQUIRE( tChildIndex == tInputTree( l ) );
                }

                // delete background mesh
                delete tBackgroundMesh;

                // delete settings object
                delete tParameters;
            }

                //-------------------------------------------------------------------------------

            SECTION( "Background mesh 3D: test calc_child_index() function" )
            {
                // create settings object
                auto tParameters = new Parameters;

                // set number of elements
                tParameters->set_number_of_elements_per_dimension( 4, 6, 4 );

                // set buffer size to zero
                tParameters->set_refinement_buffer( 0 );
                tParameters->set_staircase_buffer( 0 );

                tParameters->set_lagrange_orders( { 2 } );
                tParameters->set_lagrange_patterns( { 0 } );

                // deactivate truncation
                tParameters->set_bspline_truncation( false );

                // create factory
                Factory tFactory( tParameters );

                // create background mesh object
                Background_Mesh_Base* tBackgroundMesh = tFactory.create_background_mesh();

                // update element table
                tBackgroundMesh->collect_active_elements();

                // create alternating pedigree path
                Matrix< DDUMat > tInputTree( gMaxNumberOfLevels - 1, 1 );
                uint tChildIndex = 0;
                for ( uint l = 0; l < gMaxNumberOfLevels - 1; ++l )
                {
                    tInputTree( l ) = tChildIndex++;
                    if ( tChildIndex == 8 )
                    {
                        tChildIndex = 0;
                    }
                }

                // get first active element on proc
                Background_Element_Base* tElement = tBackgroundMesh->get_element( 0 );

                // refine element up to max possible level
                for ( uint l = 0; l < gMaxNumberOfLevels - 1; ++l )
                {
                    // call refinement procedure
                    tBackgroundMesh->refine_element( tElement, false );

                    // get child of element
                    tElement = tElement->get_child( tInputTree( l ) );

                    // get ijk position of element
                    const luint* tIJK = tElement->get_ijk();

                    // calculate child index
                    tChildIndex = tBackgroundMesh->calc_child_index( tIJK[ 0 ], tIJK[ 1 ], tIJK[ 2 ] );

                    // make sure that index is correct
                    REQUIRE( tChildIndex == tInputTree( l ) );
                }

                // delete background mesh
                delete tBackgroundMesh;

                // delete settings object
                delete tParameters;
            }
                //-------------------------------------------------------------------------------

            SECTION( "Background mesh 2D: test neighborhood calculation" )
            {
                //
                // In this test, a 6x4 mesh is generated and uniformly refined
                // two times. We pick elements near the border of the proc domain,
                // manually calculate the subdomain ID and test if the neighbors
                // were found correctly.
                //

                // create settings object
                auto tParameters = new Parameters;

                // set number of elements
                tParameters->set_number_of_elements_per_dimension( 6, 4 );

                // set buffer size to zero
                tParameters->set_refinement_buffer( 0 );
                tParameters->set_staircase_buffer( 0 );

                tParameters->set_lagrange_orders( { 2 } );
                tParameters->set_lagrange_patterns( { 0 } );

                // deactivate truncation
                tParameters->set_bspline_truncation( false );

                // create factory
                Factory tFactory( tParameters );

                // create background mesh object
                Background_Mesh_Base* tBackgroundMesh = tFactory.create_background_mesh();

                // update element table
                tBackgroundMesh->collect_active_elements();

                // max level to which we refine to
                uint tLevel = 2;

                // refine the whole mesh two times
                for ( uint l = 0; l < tLevel; ++l )
                {
                    auto tNumberOfElements = tBackgroundMesh->get_number_of_active_elements_on_proc();

                    // refine all 16 elements
                    for ( luint k = 0; k < tNumberOfElements; ++k )
                    {
                        // get element
                        Background_Element_Base* tElement = tBackgroundMesh->get_element( k );

                        // flag element for refinement
                        tElement->put_on_refinement_queue();
                    }
                    // refine mesh
                    tBackgroundMesh->perform_refinement( 0 );
                }

                // collect neighbors
                tBackgroundMesh->collect_neighbors();

                // get number of active elements
                auto tNumberOfActiveElements = tBackgroundMesh->get_number_of_active_elements_on_proc();

                tBackgroundMesh->save_to_vtk( "BackgorundMesh_6x4.vtk" );

                // create element map so that we can access elements over global ID
                map< luint, luint > tElementMap;

                // loop over all elements on proc
                for ( luint k = 0; k < tNumberOfActiveElements; ++k )
                {
                    // pick element
                    Background_Element_Base* tElement = tBackgroundMesh->get_element( k );

                    // write ID into map
                    tElementMap[ tElement->get_hmr_id() ] = k;
                }

                // now we pick some elements and store their local indices
                // in this matrix
                Matrix< DDLUMat > tElements;

                if ( par_size() == 1 )
                {
                    // pick an element in the middle
                    tElements.set_size( 1, 1, tElementMap.find( 1138 ) );
                }
                else if ( par_size() == 2 )
                {
                    // pick two elements near a point where both procs meet
                    tElements.set_size( 2, 1 );
                    if ( par_rank() == 0 )
                    {
                        tElements( 0 ) = tElementMap.find( 1138 );
                        tElements( 1 ) = tElementMap.find( 1139 );
                    }
                    else
                    {
                        tElements( 0 ) = tElementMap.find( 1140 );
                        tElements( 1 ) = tElementMap.find( 1142 );
                    }
                }
                else if ( par_size() == 4 )
                {
                    // pick four elements at the corner where all four procs meet
                    tElements.set_size( 4, 1 );
                    if ( par_rank() == 0 )
                    {
                        tElements( 0 ) = tElementMap.find( 978 );
                        tElements( 1 ) = tElementMap.find( 979 );
                        tElements( 2 ) = tElementMap.find( 1018 );
                        tElements( 3 ) = tElementMap.find( 1019 );
                    }
                    else if ( par_rank() == 1 )
                    {
                        tElements( 0 ) = tElementMap.find( 1058 );
                        tElements( 1 ) = tElementMap.find( 1059 );
                        tElements( 2 ) = tElementMap.find( 1098 );
                        tElements( 3 ) = tElementMap.find( 1099 );
                    }
                    else if ( par_rank() == 2 )
                    {
                        tElements( 0 ) = tElementMap.find( 980 );
                        tElements( 1 ) = tElementMap.find( 981 );
                        tElements( 2 ) = tElementMap.find( 1020 );
                        tElements( 3 ) = tElementMap.find( 1021 );
                    }
                    else
                    {
                        tElements( 0 ) = tElementMap.find( 1060 );
                        tElements( 1 ) = tElementMap.find( 1061 );
                        tElements( 2 ) = tElementMap.find( 1100 );
                        tElements( 3 ) = tElementMap.find( 1101 );
                    }
                }

                // loop over all selected elements
                for ( luint k = 0; k < tElements.length(); ++k )
                {
                    // pick an element
                    Background_Element_Base* tElement = tBackgroundMesh->get_element( tElements( k ) );

                    // get ijk position of element
                    const luint* tElIJ = tElement->get_ijk();

                    // calculate ij positions for neighbor elements
                    Matrix< DDLUMat > tIJ( 2, 8 );

                    // neighbor 0
                    tIJ( 0, 0 ) = tElIJ[ 0 ];
                    tIJ( 1, 0 ) = tElIJ[ 1 ] - 1;

                    // neighbor 1
                    tIJ( 0, 1 ) = tElIJ[ 0 ] + 1;
                    tIJ( 1, 1 ) = tElIJ[ 1 ];

                    // neighbor 2
                    tIJ( 0, 2 ) = tElIJ[ 0 ];
                    tIJ( 1, 2 ) = tElIJ[ 1 ] + 1;

                    // neighbor 3
                    tIJ( 0, 3 ) = tElIJ[ 0 ] - 1;
                    tIJ( 1, 3 ) = tElIJ[ 1 ];

                    // neighbor 4
                    tIJ( 0, 4 ) = tElIJ[ 0 ] - 1;
                    tIJ( 1, 4 ) = tElIJ[ 1 ] - 1;

                    // neighbor 5
                    tIJ( 0, 5 ) = tElIJ[ 0 ] + 1;
                    tIJ( 1, 5 ) = tElIJ[ 1 ] - 1;

                    // neighbor 6
                    tIJ( 0, 6 ) = tElIJ[ 0 ] + 1;
                    tIJ( 1, 6 ) = tElIJ[ 1 ] + 1;

                    // neighbor 7
                    tIJ( 0, 7 ) = tElIJ[ 0 ] - 1;
                    tIJ( 1, 7 ) = tElIJ[ 1 ] + 1;

                    // loop over all neighbors
                    for ( uint e = 0; e < 8; ++e )
                    {
                        // get neighbor of element
                        Background_Element_Base* tNeighbor = tElement->get_neighbor( e );

                        // calculate expected id of element
                        luint tDomainID = tBackgroundMesh->calc_domain_id_of_element( tLevel, tIJ( 0, e ),
                                                                                             tIJ( 1, e ) );

                        // test if domain ID is correct
                        REQUIRE( tDomainID == tNeighbor->get_hmr_id() );
                    }
                }

                // delete mesh
                delete tBackgroundMesh;

                // delete settings object
                delete tParameters;
            }

                //-------------------------------------------------------------------------------

            SECTION( "Background mesh 3D: test neighborhood calculation" )
            {
                // create settings object
                auto tParameters = new Parameters;

                // set number of elements
                tParameters->set_number_of_elements_per_dimension( 4, 2, 3 );

                // set buffer size to zero
                tParameters->set_refinement_buffer( 0 );
                tParameters->set_staircase_buffer( 0 );

                // deactivate truncation
                tParameters->set_bspline_truncation( false );

                // create factory
                Factory tFactory( tParameters );

                // create background mesh object
                Background_Mesh_Base* tBackgroundMesh = tFactory.create_background_mesh();

                // update element table
                tBackgroundMesh->collect_active_elements();

                // max level to which we refine to
                uint tLevel = 3;

                // refine the whole mesh three times
                for ( uint l = 0; l < tLevel; ++l )
                {
                    // ask background mesh for number of elements
                    auto tNumberOfElements = tBackgroundMesh->get_number_of_active_elements_on_proc();

                    // refine every element
                    for ( luint k = 0; k < tNumberOfElements; ++k )
                    {
                        // get element
                        Background_Element_Base* tElement = tBackgroundMesh->get_element( k );

                        //flag element for refinement
                        tElement->put_on_refinement_queue();
                    }

                    // refine mesh
                    tBackgroundMesh->perform_refinement( 0 );
                }

                // ask background mesh for number of elements on proc
                auto tNumberOfElementsOnProc = tBackgroundMesh->get_number_of_active_elements_on_proc_including_aura();

                // pointer to element that is to be tested
                Background_Element_Base* tElement = tBackgroundMesh->get_element_from_proc_domain_including_aura(0 );

                // find element 40271 ( this is a bit brute force, but for the test, it is fast enough )
                // in parallel, this element has neighbors in the aura.

                for ( luint k = 0; k < tNumberOfElementsOnProc; ++k )
                {
                    tElement = tBackgroundMesh->get_element_from_proc_domain_including_aura( k );

                    if ( tElement->get_hmr_id() == 40271 )
                    {
                        break;
                    }
                }

                // calculate neighbor stencil
                const luint* tElIJK = tElement->get_ijk();

                // extract i j and k
                luint tI = tElIJK[ 0 ];
                luint tJ = tElIJK[ 1 ];
                luint tK = tElIJK[ 2 ];

                // calculate positions of neighbor elements
                Matrix< DDLUMat > tIJK( 3, 26 );

                // neighbor 0
                tIJK( 0, 0 ) = tI;
                tIJK( 1, 0 ) = tJ - 1;
                tIJK( 2, 0 ) = tK;

                // neighbor 1
                tIJK( 0, 1 ) = tI + 1;
                tIJK( 1, 1 ) = tJ;
                tIJK( 2, 1 ) = tK;

                // neighbor 2
                tIJK( 0, 2 ) = tI;
                tIJK( 1, 2 ) = tJ + 1;
                tIJK( 2, 2 ) = tK;

                // neighbor 3
                tIJK( 0, 3 ) = tI - 1;
                tIJK( 1, 3 ) = tJ;
                tIJK( 2, 3 ) = tK;

                // neighbor 4
                tIJK( 0, 4 ) = tI;
                tIJK( 1, 4 ) = tJ;
                tIJK( 2, 4 ) = tK - 1;

                // neighbor 5
                tIJK( 0, 5 ) = tI;
                tIJK( 1, 5 ) = tJ;
                tIJK( 2, 5 ) = tK + 1;

                // neighbor 6
                tIJK( 0, 6 ) = tI;
                tIJK( 1, 6 ) = tJ - 1;
                tIJK( 2, 6 ) = tK - 1;

                // neighbor 7
                tIJK( 0, 7 ) = tI + 1;
                tIJK( 1, 7 ) = tJ;
                tIJK( 2, 7 ) = tK - 1;

                // neighbor 8
                tIJK( 0, 8 ) = tI;
                tIJK( 1, 8 ) = tJ + 1;
                tIJK( 2, 8 ) = tK - 1;

                // neighbor 9
                tIJK( 0, 9 ) = tI - 1;
                tIJK( 1, 9 ) = tJ;
                tIJK( 2, 9 ) = tK - 1;

                // neighbor 10
                tIJK( 0, 10 ) = tI - 1;
                tIJK( 1, 10 ) = tJ - 1;
                tIJK( 2, 10 ) = tK;

                // neighbor 11
                tIJK( 0, 11 ) = tI + 1;
                tIJK( 1, 11 ) = tJ - 1;
                tIJK( 2, 11 ) = tK;

                // neighbor 12
                tIJK( 0, 12 ) = tI + 1;
                tIJK( 1, 12 ) = tJ + 1;
                tIJK( 2, 12 ) = tK;

                // neighbor 13
                tIJK( 0, 13 ) = tI - 1;
                tIJK( 1, 13 ) = tJ + 1;
                tIJK( 2, 13 ) = tK;

                // neighbor 14
                tIJK( 0, 14 ) = tI;
                tIJK( 1, 14 ) = tJ - 1;
                tIJK( 2, 14 ) = tK + 1;

                // neighbor 15
                tIJK( 0, 15 ) = tI + 1;
                tIJK( 1, 15 ) = tJ;
                tIJK( 2, 15 ) = tK + 1;

                // neighbor 16
                tIJK( 0, 16 ) = tI;
                tIJK( 1, 16 ) = tJ + 1;
                tIJK( 2, 16 ) = tK + 1;

                // neighbor 17
                tIJK( 0, 17 ) = tI - 1;
                tIJK( 1, 17 ) = tJ;
                tIJK( 2, 17 ) = tK + 1;

                // neighbor 18
                tIJK( 0, 18 ) = tI - 1;
                tIJK( 1, 18 ) = tJ - 1;
                tIJK( 2, 18 ) = tK - 1;

                // neighbor 19
                tIJK( 0, 19 ) = tI + 1;
                tIJK( 1, 19 ) = tJ - 1;
                tIJK( 2, 19 ) = tK - 1;

                // neighbor 20
                tIJK( 0, 20 ) = tI + 1;
                tIJK( 1, 20 ) = tJ + 1;
                tIJK( 2, 20 ) = tK - 1;

                // neighbor 21
                tIJK( 0, 21 ) = tI - 1;
                tIJK( 1, 21 ) = tJ + 1;
                tIJK( 2, 21 ) = tK - 1;

                // neighbor 22
                tIJK( 0, 22 ) = tI - 1;
                tIJK( 1, 22 ) = tJ - 1;
                tIJK( 2, 22 ) = tK + 1;

                // neighbor 23
                tIJK( 0, 23 ) = tI + 1;
                tIJK( 1, 23 ) = tJ - 1;
                tIJK( 2, 23 ) = tK + 1;

                // neighbor 24
                tIJK( 0, 24 ) = tI + 1;
                tIJK( 1, 24 ) = tJ + 1;
                tIJK( 2, 24 ) = tK + 1;

                // neighbor 25
                tIJK( 0, 25 ) = tI - 1;
                tIJK( 1, 25 ) = tJ + 1;
                tIJK( 2, 25 ) = tK + 1;

                // loop over all neighbors
                for ( uint e = 0; e < 26; ++e )
                {
                    // get neighbor of element
                    Background_Element_Base* tNeighbor = tElement->get_neighbor( e );

                    // calculate expected id of element
                    luint tDomainID = tBackgroundMesh->calc_domain_id_of_element( tLevel, tIJK( 0, e ),
                                                                                         tIJK( 1, e ), tIJK( 2, e ) );

                    // test if domain ID is correct
                    REQUIRE( tDomainID == tNeighbor->get_hmr_id() );
                }

                // delete mesh
                delete tBackgroundMesh;

                // delete settings object
                delete tParameters;
            }
            //-------------------------------------------------------------------------------
        }    // end if par_rank() == 1, 2, or 4

        if ( par_size() == 1 )
        {
            //-------------------------------------------------------------------------------

            SECTION( "Background mesh 2D: test get_neighbors_from_same_level() function" )
            {
                // create settings object
                auto tParameters = new Parameters;

                // set number of elements
                tParameters->set_number_of_elements_per_dimension( 6, 6 );

                // set buffer size to one
                tParameters->set_refinement_buffer( 0 );
                tParameters->set_staircase_buffer( 0 );

                // deactivate truncation
                tParameters->set_bspline_truncation( false );

                // create factory
                Factory tFactory( tParameters );

                // create background mesh object
                Background_Mesh_Base* tBackgroundMesh = tFactory.create_background_mesh();

                // get number of elements
                luint tNumberOfActiveElements = tBackgroundMesh->get_number_of_active_elements_on_proc();

                // refine all elements on first level
                for ( luint k = 0; k < tNumberOfActiveElements; ++k )
                {
                    tBackgroundMesh->get_element( k )->put_on_refinement_queue();
                }

                // perform refinement
                tBackgroundMesh->perform_refinement( 0 );

                // pick element in the middle
                Background_Element_Base* tElement = tBackgroundMesh->get_element( 81 );

                Vector< Background_Element_Base* > tNeighbors;

                for ( uint tOrder = 1; tOrder <= 2; ++tOrder )
                {
                    // number of expected neighbors
                    luint tNumberOfNeighbors = std::pow( 2 * tOrder + 1,
                                                                tParameters->get_number_of_dimensions() ) - 1;

                    // get IJK of this element
                    const luint* tIJK = tElement->get_ijk();

                    // initialize counter
                    luint tCount = 0;

                    Matrix< DDLUMat > tExpectedIDs( tNumberOfNeighbors, 1 );

                    // loop over all expected neighbors and calculate domain id
                    for ( uint j = tIJK[ 1 ] - tOrder; j <= tIJK[ 1 ] + tOrder; ++j )
                    {
                        for ( uint i = tIJK[ 0 ] - tOrder; i <= tIJK[ 0 ] + tOrder; ++i )
                        {
                            if ( !( i == tIJK[ 0 ] && j == tIJK[ 1 ] ) )
                            {
                                tExpectedIDs( tCount++ ) = tBackgroundMesh->calc_domain_id_of_element( 1, i, j );
                            }
                        }
                    }

                    // sort
                    Matrix< DDLUMat > tExpectedUniqueIDs;
                    unique( tExpectedIDs, tExpectedUniqueIDs );

                    Matrix< DDLUMat > tCalculatedIDs( tNumberOfNeighbors, 1 );

                    tElement->get_neighbors_from_same_level( tOrder, tNeighbors );

                    // reset counter
                    tCount = 0;

                    // copy domain IDs from neighbors
                    for ( auto tNeighbor: tNeighbors )
                    {
                        tCalculatedIDs( tCount++ ) = tNeighbor->get_hmr_id();
                    }

                    // test for correct size
                    REQUIRE( tCount == tNumberOfNeighbors );

                    // make result unique
                    Matrix< DDLUMat > tCalculatedUniqueIDs;
                    unique( tCalculatedIDs, tCalculatedUniqueIDs );

                    // make sure that IDs are correct
                    bool tOK = true;
                    for ( luint k = 0; k < tNumberOfNeighbors; ++k )
                    {
                        tOK = tOK && tCalculatedUniqueIDs( k ) == tExpectedUniqueIDs( k );
                    }

                    // request correct IDs
                    REQUIRE( tOK );
                }
                // delete background mesh
                delete tBackgroundMesh;

                // delete settings object
                delete tParameters;
            }
                //-------------------------------------------------------------------------------

            SECTION( "Background mesh 3D: test get_neighbors_from_same_level() function" )
            {
                // create settings object
                auto tParameters = new Parameters;

                // set number of elements
                tParameters->set_number_of_elements_per_dimension( 6, 6, 6 );

                // set buffer size to one
                tParameters->set_refinement_buffer( 0 );
                tParameters->set_staircase_buffer( 0 );

                // deactivate truncation
                tParameters->set_bspline_truncation( false );

                // create factory
                Factory tFactory( tParameters );

                // create background mesh object
                Background_Mesh_Base* tBackgroundMesh = tFactory.create_background_mesh();

                // get number of elements
                luint tNumberOfActiveElements = tBackgroundMesh->get_number_of_active_elements_on_proc();

                // refine all elements on first level
                for ( luint k = 0; k < tNumberOfActiveElements; ++k )
                {
                    tBackgroundMesh->get_element( k )->put_on_refinement_queue();
                }

                // perform refinement
                tBackgroundMesh->perform_refinement( 0 );

                // pick an element in the middle
                Background_Element_Base* tElement = tBackgroundMesh->get_element( 1025 );

                Vector< Background_Element_Base* > tNeighbors;

                for ( uint tOrder = 1; tOrder <= 2; ++tOrder )
                {
                    // number of expected neighbors
                    luint tNumberOfNeighbors = std::pow( 2 * tOrder + 1,
                                                                tParameters->get_number_of_dimensions() ) - 1;

                    // get IJK of this element
                    const luint* tIJK = tElement->get_ijk();

                    // initialize counter
                    luint tCount = 0;

                    Matrix< DDLUMat > tExpectedIDs( tNumberOfNeighbors, 1 );

                    // loop over all expected neighbors and calculate domain id
                    for ( uint k = tIJK[ 2 ] - tOrder; k <= tIJK[ 2 ] + tOrder; ++k )
                    {
                        for ( uint j = tIJK[ 1 ] - tOrder; j <= tIJK[ 1 ] + tOrder; ++j )
                        {
                            for ( uint i = tIJK[ 0 ] - tOrder; i <= tIJK[ 0 ] + tOrder; ++i )
                            {
                                if ( !( i == tIJK[ 0 ] && j == tIJK[ 1 ] && k == tIJK[ 2 ] ) )
                                {
                                    tExpectedIDs( tCount++ ) = tBackgroundMesh->calc_domain_id_of_element( 1, i, j, k );
                                }
                            }
                        }
                    }

                    // sort
                    Matrix< DDLUMat > tUniqueIDs;
                    unique( tExpectedIDs, tUniqueIDs );

                    Matrix< DDLUMat > tCalculatedIDs( tNumberOfNeighbors, 1 );

                    tElement->get_neighbors_from_same_level( tOrder, tNeighbors );

                    // reset counter
                    tCount = 0;

                    // copy domain IDs from neighbors
                    for ( auto tNeighbor: tNeighbors )
                    {
                        tCalculatedIDs( tCount++ ) = tNeighbor->get_hmr_id();
                    }

                    // test for correct size
                    REQUIRE( tCount == tNumberOfNeighbors );

                    // make result unique
                    Matrix< DDLUMat > tCalculatedUniqueIDs;
                    unique( tCalculatedIDs, tCalculatedUniqueIDs );

                    // make sure that IDs are correct
                    bool tOK = true;
                    for ( luint k = 0; k < tNumberOfNeighbors; ++k )
                    {
                        tOK = tOK && tCalculatedUniqueIDs( k ) == tUniqueIDs( k );
                    }

                    REQUIRE( tOK );
                }

                // delete background mesh
                delete tBackgroundMesh;

                // delete settings object
                delete tParameters;
            }
        } // end serial case
        //-------------------------------------------------------------------------------
    }    // end test
}    // namespace moris::hmr
