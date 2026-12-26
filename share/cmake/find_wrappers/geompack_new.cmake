# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.

find_package(GEOPK REQUIRED)
set(MORIS_GEOMPACK_LIBRARIES ${GEOPK_LIBRARIES})
set(MORIS_GEOMPACK_INCLUDE_DIRS "")
set(MORIS_GEOMPACK_DEFINITIONS MORIS_HAVE_GEOMPACK)

if(NOT TARGET ${MORIS}::geompack)
    add_library(${MORIS}::geompack INTERFACE IMPORTED GLOBAL)
    # Attach feature and runtime requirements to the imported target so installed
    # component consumers receive them without directory-wide definitions.
    target_compile_definitions(${MORIS}::geompack INTERFACE MORIS_HAVE_GEOMPACK)
    target_link_libraries(${MORIS}::geompack INTERFACE GEOPK::geompack ${MORIS_LIB_GFortran})
endif()
