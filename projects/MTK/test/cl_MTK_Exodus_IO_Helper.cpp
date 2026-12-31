/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_MTK_Exodus_IO_Helper.cpp
 *
 */

#include "catch.hpp"

#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"

#include "paths.hpp"

#include <cstdio>
#include <fstream>
#include <string>

namespace moris
{
    namespace mtk
    {
        TEST_CASE("Parallel Exodus IO Helper","[EXO_IO_2P]")
        {
            if(par_size() == 2)
            {
                // TODO: use an existing exo file
                std::string tPrefix = moris::get_base_moris_dir();
                std::string tFileOutput = tPrefix + "projects/MTK/test/Test_Files/mtk_2_proc_test.exo";

                // File with element cmap; written to the run directory, such that the stored file does not change
                std::string tFileOutputwElemCmap = "mtk_2_proc_test_elem_cmap.exo";

                // initialize exodus io help
                Exodus_IO_Helper tExoIO( tFileOutput, 0, true );

                // element cmap data;
                if(par_rank() == 0)
                {
                    Matrix<IdMat> tElementIdsOnBoundary ={{1}};
                    Matrix<IdMat> tSideOrdinalOnBoundary ={{5}};
                    Matrix<IdMat> tSideSharedProc ={{1}};
                    // Create a new exodus file with element cmaps
                    tExoIO.create_new_exo_with_elem_cmaps_from_existing_exo(tFileOutputwElemCmap,tElementIdsOnBoundary,tSideOrdinalOnBoundary,tSideSharedProc);
                }
                else if(par_rank() == 1)
                {
                    Matrix<IdMat> tElementIdsOnBoundary ={{1}};
                    Matrix<IdMat> tSideOrdinalOnBoundary ={{5}};
                    Matrix<IdMat> tSideSharedProc ={{0}};
                    // Create a new exodus file with element cmaps
                    tExoIO.create_new_exo_with_elem_cmaps_from_existing_exo(tFileOutputwElemCmap,tElementIdsOnBoundary,tSideOrdinalOnBoundary,tSideSharedProc);
                }
            }
        }

        //--------------------------------------------------------------------------------------------------------------

        // Writing meshes in parallel adds the element communication map to the file that was just written.
        TEST_CASE( "Parallel Exodus IO Helper replaces the file it was created from", "[EXO_IO_2P]" )
        {
            if ( par_size() == 2 )
            {
                // copy the part of this rank, so the stored file does not change
                const std::string tSuffix = ".2." + std::to_string( par_rank() );
                const std::string tSource = moris::get_base_moris_dir() + "projects/MTK/test/Test_Files/mtk_2_proc_test.exo" + tSuffix;
                std::string       tFile   = "mtk_exodus_replace_test.exo";
                {
                    std::ifstream tInput( tSource, std::ios::binary );
                    std::ofstream tOutput( tFile + tSuffix, std::ios::binary );
                    REQUIRE( tInput.good() );
                    tOutput << tInput.rdbuf();
                }

                // replace the file by one with an element communication map
                int              tNumNodes    = 0;
                int              tNumElements = 0;
                Matrix< DDRMat > tCoordinate;
                {
                    Exodus_IO_Helper tExoIO( tFile, 0, true );
                    tNumNodes    = tExoIO.get_number_of_nodes();
                    tNumElements = tExoIO.get_number_of_elements();
                    tCoordinate  = tExoIO.get_nodal_coordinate( tExoIO.get_node_id( 0 ) );

                    Matrix< IdMat > tElementIds   = { { 1 } };
                    Matrix< IdMat > tSideOrdinals = { { 5 } };
                    Matrix< IdMat > tSharedProcs  = { { 1 - par_rank() } };
                    tExoIO.create_new_exo_with_elem_cmaps_from_existing_exo( tFile, tElementIds, tSideOrdinals, tSharedProcs );
                }

                // the new file contains the same mesh
                {
                    Exodus_IO_Helper tExoIO( tFile, 0, true );
                    CHECK( tExoIO.get_number_of_nodes() == tNumNodes );
                    CHECK( tExoIO.get_number_of_elements() == tNumElements );

                    const Matrix< DDRMat > tNewCoordinate = tExoIO.get_nodal_coordinate( tExoIO.get_node_id( 0 ) );
                    REQUIRE( tNewCoordinate.numel() == tCoordinate.numel() );
                    for ( uint iDim = 0; iDim < tCoordinate.numel(); iDim++ )
                    {
                        CHECK( tNewCoordinate( iDim ) == tCoordinate( iDim ) );
                    }
                }

                std::remove( ( tFile + tSuffix ).c_str() );
            }
        }
    }
}

