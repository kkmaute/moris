/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_SDF_Core.cpp
 *
 */

#include <memory>
#include <string>
#include <catch.hpp>

// core
#include "moris_typedefs.hpp"
#include "paths.hpp"

// comm
#include "cl_Communication_Manager.hpp"    // COM/src
#include "cl_Communication_Tools.hpp"      // COM/src

// linalg
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "op_minus.hpp"
#include "op_equal_equal.hpp"
#include "fn_norm.hpp"
#include "fn_all_true.hpp"

#include "cl_MTK_Mesh_Factory.hpp"

// SDF
#include "cl_SDF_Mesh.hpp"
#include "cl_SDF_Core.hpp"
#include "cl_SDF_Object.hpp"

using namespace moris;

TEST_CASE(
        "gen::sdf::Generator",
        "[geomeng],[sdf],[Triangle]" )
{
    if ( par_size() == 1 )
    {
        // get root from environment
        std::string tMorisRoot = moris::get_base_moris_dir();

        SECTION( "SDF Core: Raycast Test 3D" )
        {
            // determine path for object file
            std::string tObjectPath = tMorisRoot + "/projects/GEN/SDF/test/data/tetrahedron.obj";

            // determine path for mesh file
            std::string tMeshPath = tMorisRoot + "/projects/GEN/SDF/test/data/TensorMesh.g";

            // create triangle object
            sdf::Object tObject( tObjectPath );

            // load MTK mesh from file
            mtk::Mesh *tInput = mtk::create_interpolation_mesh( mtk::MeshType::STK, tMeshPath, nullptr );

            // create SDF wrapper for mesh
            sdf::Mesh tMesh( tInput );

            // create core
            sdf::Core tCore( tMesh, tObject );

            Matrix< IndexMat > tElementsAtSurfaceExpect;

            if ( par_size() == 1 )
            {
                Matrix< IndexMat > tElementsAtSurfaceExpect;
                Matrix< IndexMat > tElementsInVolumeExpect;

                tElementsAtSurfaceExpect = {
                    { 73 }, { 74 }, { 75 }, { 76 }, { 77 }, { 78 }, { 81 }, { 82 }, { 83 }, { 84 }, { 85 }, { 86 }, { 90 }, { 91 }, { 92 }, { 93 }, { 98 }, { 99 }, { 100 }, { 101 }, { 107 }, { 108 }, { 115 }, { 116 }, { 137 }, { 138 }, { 139 }, { 140 }, { 141 }, { 142 }, { 145 }, { 146 }, { 149 }, { 150 }, { 154 }, { 155 }, { 156 }, { 157 }, { 162 }, { 163 }, { 164 }, { 165 }, { 171 }, { 172 }, { 179 }, { 180 }, { 201 }, { 202 }, { 203 }, { 204 }, { 205 }, { 206 }, { 209 }, { 210 }, { 211 }, { 212 }, { 213 }, { 214 }, { 218 }, { 219 }, { 220 }, { 221 }, { 227 }, { 228 }, { 235 }, { 236 }
                };

                tElementsInVolumeExpect = {
                    { 147 }, { 148 }
                };

                Matrix< IndexMat > tElementsAtSurface;
                Matrix< IndexMat > tElementsInVolume;

                tCore.calculate_raycast(
                        tElementsAtSurface,
                        tElementsInVolume );

                REQUIRE( tElementsAtSurface.numel() == 66 );
                REQUIRE( tElementsInVolume.numel() == 2 );
                CHECK( all_true( tElementsAtSurface == tElementsAtSurfaceExpect ) );
                CHECK( all_true( tElementsInVolume == tElementsInVolumeExpect ) );
            }

            // tidy up
            delete tInput;
        }
    }
}

// The one-output and two-output APIs must agree on each local partition, including
// zero intersections. All ranks construct the mesh and participate in its collectives.
TEST_CASE( "SDF raycast overloads agree for intersecting and empty surfaces", "[sdf][sdf-core-regression]" )
{
    const std::string tDataPath = get_base_moris_dir() + "projects/GEN/SDF/test/data/";
    // Ioss partitions this generated mesh for each MPI process count; the stored
    // serial TensorMesh.g fixture has no corresponding partitioned Exodus files.
    std::unique_ptr< mtk::Mesh > tInput( mtk::create_interpolation_mesh( mtk::MeshType::STK,
            "generated:4x4x4|bbox:0,0,0,2,2,2",
            nullptr ) );
    sdf::Mesh                    tMesh( tInput.get() );

    for ( bool tOutside : { false, true } )
    {
        const real         tOffset = tOutside ? 100.0 : 0.0;
        sdf::Object        tObject( tDataPath + "tetrahedron.obj", 1e-8, { tOffset, tOffset, tOffset } );
        sdf::Core          tCore( tMesh, tObject );
        Matrix< IndexMat > tSurfaceOnly;
        Matrix< IndexMat > tSurface;
        Matrix< IndexMat > tVolume;

        CHECK_NOTHROW( tCore.calculate_raycast( tSurfaceOnly ) );
        CHECK_NOTHROW( tCore.calculate_raycast( tSurface, tVolume ) );
        REQUIRE( tSurfaceOnly.numel() == tSurface.numel() );

        for ( uint i = 0; i < tSurface.numel(); ++i )
        {
            CHECK( tSurfaceOnly( i ) == tSurface( i ) );
        }

        if ( tOutside )
        {
            CHECK( tSurface.numel() == 0 );
            CHECK( tVolume.numel() == 0 );
        }
        else
        {
            uint tLocalSurfaceCount = tSurface.numel();
            CHECK( sum_all( tLocalSurfaceCount ) > 0 );
        }
    }
}
