/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_MTK_Load_External_Surface_Mesh.cpp
 *
 */

#include "fn_MTK_Load_External_Surface_Mesh.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <vector>

#include "fn_assert.hpp"

namespace moris::mtk
{
    External_Surface_Mesh load_external_surface_mesh(
            const std::string&    aFilePath,
            const Vector< real >& aOffsets,
            const Vector< real >& aScale )
    {
        const auto tExtensionStart = aFilePath.find_last_of( '.' );
        const auto tExtension      = tExtensionStart == std::string::npos ? std::string{} : aFilePath.substr( tExtensionStart );
        const bool tIsStl          = tExtension == ".stl";
        MORIS_ERROR( tIsStl || tExtension == ".obj", "Unsupported surface mesh format: %s.", aFilePath.c_str() );

        std::ifstream tFile( aFilePath );
        MORIS_ERROR( tFile.is_open(), "Could not open surface mesh: %s.", aFilePath.c_str() );

        uint                  tDimension = tIsStl ? 3 : 0;
        std::vector< real >   tCoordinates;
        External_Surface_Mesh tMesh;

        Vector< moris_index > tStlFacet;
        bool                  tInStlFacet = false;
        std::string           tLine;
        while ( std::getline( tFile, tLine ) )
        {
            std::istringstream tRecord( tLine.substr( 0, tLine.find( '#' ) ) );
            std::string        tKeyword;
            tRecord >> tKeyword;

            if ( ( !tIsStl && tKeyword == "v" ) || ( tIsStl && tKeyword == "vertex" ) )
            {
                const auto  tStart = tCoordinates.size();
                std::string tToken;
                while ( tRecord >> tToken )
                {
                    std::istringstream tValue( tToken );
                    real               tCoordinate = 0.0;
                    tValue >> tCoordinate;
                    MORIS_ERROR( !tValue.fail() && tValue.eof() && std::isfinite( tCoordinate ),
                            "Invalid vertex coordinate in %s.",
                            aFilePath.c_str() );
                    tCoordinates.push_back( tCoordinate );
                }

                const auto tCount = tCoordinates.size() - tStart;
                if ( tDimension == 0 )
                {
                    MORIS_ERROR( tCount == 2 || tCount == 3, "Invalid vertex dimension in %s.", aFilePath.c_str() );
                    tDimension = tCount;
                }
                MORIS_ERROR( tCount == tDimension, "Inconsistent vertex dimension in %s.", aFilePath.c_str() );

                if ( tIsStl )
                {
                    MORIS_ERROR( tInStlFacet && tStlFacet.size() < 3, "Invalid STL vertex in %s.", aFilePath.c_str() );
                    tStlFacet.push_back( tStart / tDimension );
                }
            }
            else if ( !tIsStl && tKeyword == "f" )
            {
                Vector< moris_index > tFacet;
                std::string           tToken;
                while ( tRecord >> tToken )
                {
                    // OBJ facets may carry texture and normal indices after the vertex index.
                    const auto         tVertex = tToken.substr( 0, tToken.find( '/' ) );
                    std::istringstream tIndexRecord( tVertex );
                    moris_index        tIndex = 0;
                    tIndexRecord >> tIndex;
                    MORIS_ERROR( !tIndexRecord.fail() && tIndexRecord.eof() && tIndex > 0,
                            "Invalid OBJ facet vertex index in %s.",
                            aFilePath.c_str() );
                    tFacet.push_back( tIndex - 1 );
                }
                tMesh.mFacets.push_back( std::move( tFacet ) );
            }
            else if ( tIsStl && tKeyword == "facet" )
            {
                MORIS_ERROR( !tInStlFacet, "Nested STL facets in %s.", aFilePath.c_str() );
                tInStlFacet = true;
            }
            else if ( tIsStl && tKeyword == "endfacet" )
            {
                MORIS_ERROR( tInStlFacet && tStlFacet.size() == 3, "Invalid STL facet in %s.", aFilePath.c_str() );
                tMesh.mFacets.push_back( tStlFacet );
                tStlFacet.clear();
                tInStlFacet = false;
            }
        }

        MORIS_ERROR( !tCoordinates.empty() && !tMesh.mFacets.empty() && !tInStlFacet,
                "Surface mesh must contain vertices and complete facets: %s.",
                aFilePath.c_str() );
        MORIS_ERROR( aOffsets.size() >= tDimension && aScale.size() >= tDimension,
                "Surface mesh offsets and scales must cover every spatial dimension." );

        const auto tNumVertices = tCoordinates.size() / tDimension;
        for ( const auto& tFacet : tMesh.mFacets )
        {
            MORIS_ERROR( tFacet.size() == tDimension, "Invalid facet size in %s.", aFilePath.c_str() );
            for ( moris_index tIndex : tFacet )
            {
                MORIS_ERROR( static_cast< size_t >( tIndex ) < tNumVertices, "Invalid facet vertex index in %s.", aFilePath.c_str() );
            }
        }

        tMesh.mCoordinates.set_size( tDimension, tNumVertices );
        for ( size_t i = 0; i < tNumVertices; ++i )
        {
            for ( uint d = 0; d < tDimension; ++d )
            {
                const real tCoordinate = tCoordinates[ i * tDimension + d ];
                // Preserve the OBJ high-pass convention without modifying STL coordinates.
                const real tFiltered       = !tIsStl && std::abs( tCoordinate ) <= 1e-9 ? 0.0 : tCoordinate;
                tMesh.mCoordinates( d, i ) = tFiltered * aScale( d ) + aOffsets( d );
            }
        }

        return tMesh;
    }
}    // namespace moris::mtk
