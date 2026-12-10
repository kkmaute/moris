#!/usr/bin/env python3
# Copyright (c) 2026 University of Colorado
# Licensed under the MIT license. See LICENSE.txt in the MORIS root.
"""Compile with real MPI through the wrapper in CXX-only and C/CXX clients."""
from pathlib import Path
import subprocess
import tempfile


cmake_dir = Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix="moris-mpi-configuration-") as temporary:
    root = Path(temporary)
    (root / "wrapper").mkdir()
    (root / "CMakeLists.txt").write_text('''
cmake_minimum_required(VERSION 3.17)
project(MPIConsumer LANGUAGES ${CLIENT_LANGUAGES})
set(MORIS moris)
set(MORIS_HAVE_PARALLEL ON)
if(PREIMPORT_MPI)
    find_package(MPI REQUIRED COMPONENTS ${CLIENT_LANGUAGES})
endif()
add_subdirectory(wrapper)
if(NOT TARGET MPI::MPI_CXX OR NOT TARGET moris::mpi)
    message(FATAL_ERROR "MPI targets are not visible outside the wrapper directory")
endif()
if("C" IN_LIST CLIENT_LANGUAGES AND NOT TARGET MPI::MPI_C)
    message(FATAL_ERROR "Missing enabled C MPI target")
elseif(NOT "C" IN_LIST CLIENT_LANGUAGES AND TARGET MPI::MPI_C)
    message(FATAL_ERROR "The CXX-only client acquired a C MPI dependency")
endif()
add_executable(check main.cpp)
target_link_libraries(check PRIVATE moris::mpi)
''')
    (root / "wrapper/CMakeLists.txt").write_text('''
include("${MORIS_CMAKE_DIR}/find_wrappers/mpi_new.cmake")
# Repeated inclusion must also preserve previously imported targets.
include("${MORIS_CMAKE_DIR}/find_wrappers/mpi_new.cmake")
''')
    (root / "main.cpp").write_text('''
#include <mpi.h>
int main() {
    int major = 0, minor = 0;
    return MPI_Get_version(&major, &minor) == MPI_SUCCESS && major > 0 ? 0 : 1;
}
''')
    for languages in ("CXX", "C;CXX"):
        for preimport in ("OFF", "ON"):
            build = root / (languages.replace(";", "-") + "-" + preimport)
            subprocess.run(["cmake", "-S", str(root), "-B", str(build),
                            "-DMORIS_CMAKE_DIR=" + str(cmake_dir),
                            "-DCLIENT_LANGUAGES=" + languages,
                            "-DPREIMPORT_MPI=" + preimport], check=True)
            subprocess.run(["cmake", "--build", str(build)], check=True)
            subprocess.run([str(build / "check")], check=True)
print("Real MPI CXX-only/C-CXX consumers and existing/new target imports passed.")
