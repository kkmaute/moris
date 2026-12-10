# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.

# Geompack is a Fortran library; its public MORIS interface needs no headers.
# Retain GEOPK_LIBRARIES/GEOPK_LIBRARY_DIRS for existing build configurations.
find_library(
    GEOPK_LIBRARIES
    NAMES geompack3.gcc geompack3 geompack
    HINTS ${GEOPK_LIBRARY_DIRS} $ENV{GEOPK_DIR} $ENV{GEOPK_PATH}
    PATH_SUFFIXES lib lib64
)
include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(GEOPK REQUIRED_VARS GEOPK_LIBRARIES)

if(GEOPK_FOUND)
    get_filename_component(GEOPK_LIBRARY_DIRS "${GEOPK_LIBRARIES}" DIRECTORY)
    if(NOT TARGET GEOPK::geompack)
        add_library(GEOPK::geompack UNKNOWN IMPORTED GLOBAL)
        set_target_properties(GEOPK::geompack PROPERTIES IMPORTED_LOCATION "${GEOPK_LIBRARIES}")
    endif()
endif()
mark_as_advanced(GEOPK_LIBRARIES GEOPK_LIBRARY_DIRS)
