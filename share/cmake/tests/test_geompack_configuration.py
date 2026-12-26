#!/usr/bin/env python3
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
"""Check Geompack discovery, target requirements, and installed component imports.

Uses tiny C archives to model Geompack and its separate Fortran runtime dependency.
"""
from pathlib import Path
import subprocess
import tempfile
import textwrap

cmake_dir = Path(__file__).resolve().parents[1]


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(textwrap.dedent(content))


def run(*args):
    subprocess.run([str(arg) for arg in args], check=True)


with tempfile.TemporaryDirectory(prefix="moris geompack ") as temporary:
    root = Path(temporary)
    selection = root / "selection"
    write(selection / "CMakeLists.txt", '''
        cmake_minimum_required(VERSION 3.17)
        project(GeompackSelection NONE)
        include("${MORIS_CMAKE_DIR}/moris_options.cmake")
        # Isolate XTK's optional TPL selection from unrelated MORIS dependencies.
        foreach(component IN ITEMS LINALG MTK ALG GEN TOL COM MIG)
            set(${component}_CONFIGURED_ONCE YES)
        endforeach()
        set(MORIS_DEPENDS_DIR "${MORIS_CMAKE_DIR}/dependencies")
        include("${MORIS_DEPENDS_DIR}/XTK_Depends.cmake")
        if(MORIS_HAVE_GEOMPACK)
            if(NOT "geompack" IN_LIST XTK_TPL_DEPENDENCIES)
                message(FATAL_ERROR "XTK omitted enabled Geompack")
            endif()
        elseif("geompack" IN_LIST XTK_TPL_DEPENDENCIES)
            message(FATAL_ERROR "XTK requires disabled Geompack")
        endif()
    ''')
    for enabled in ("OFF", "ON"):
        run("cmake", "-S", selection, "-B", root / ("selection-" + enabled),
            "-DMORIS_CMAKE_DIR=" + str(cmake_dir), "-DMORIS_HAVE_GEOMPACK=" + enabled)
    mock = root / "mock"
    write(mock / "CMakeLists.txt", '''
        cmake_minimum_required(VERSION 3.17)
        project(MockGeompack LANGUAGES C)
        add_library(geompack STATIC geompack.c)
        set_target_properties(geompack PROPERTIES OUTPUT_NAME geompack3.gcc)
        add_library(runtime STATIC runtime.c)
        install(TARGETS geompack runtime ARCHIVE DESTINATION lib)
    ''')
    write(mock / "geompack.c", "extern int runtime_probe(void); int geompack_probe(void) { return runtime_probe(); }\n")
    write(mock / "runtime.c", "int runtime_probe(void) { return 17; }\n")
    prefix = root / "prefix"
    run("cmake", "-S", mock, "-B", root / "mock-build", "-DCMAKE_INSTALL_PREFIX=" + str(prefix))
    run("cmake", "--build", root / "mock-build", "--target", "install")
    source = root / "source"
    runtime = prefix / "lib/libruntime.a"
    write(source / "CMakeLists.txt", '''
        cmake_minimum_required(VERSION 3.17)
        project(GeompackComponent VERSION 1.0.0 LANGUAGES CXX)
        set(MORIS moris)
        set(MORIS_VERSION 1.0.0)
        set(MORIS_VERSION_MAJOR 1)
        set(CONFIG_INSTALL_DIR share)
        set(CONFIG_BUILD_DIR "${CMAKE_BINARY_DIR}/cmake")
        set(XTK_CONFIG_INSTALL_DIR share/XTK)
        set(XTK_CONFIG_BUILD_DIR "${CONFIG_BUILD_DIR}/XTK")
        list(APPEND CMAKE_MODULE_PATH "${MORIS_CMAKE_DIR}/find_modules")
        include("${MORIS_CMAKE_DIR}/moris_options.cmake")
        include("${MORIS_CMAKE_DIR}/find_wrappers/geompack_new.cmake")
        # This fixture exports a standalone static component.
        set(MORIS_HAVE_SHARED OFF)
        # Including a wrapper twice must be harmless.
        include("${MORIS_CMAKE_DIR}/find_wrappers/geompack_new.cmake")
        add_library(XTK-lib STATIC xtk.cpp)
        target_link_libraries(XTK-lib PUBLIC moris::geompack)
        install(TARGETS XTK-lib EXPORT XTKTargets ARCHIVE DESTINATION lib)
        install(EXPORT XTKTargets DESTINATION share/XTK)
        include("${MORIS_CMAKE_DIR}/utilities/moris_package.cmake")
        moris_install_component_package(XTK TARGET XTK-lib TPLS geompack)
        add_subdirectory("${MORIS_CMAKE_DIR}/find_modules" find_modules)
        add_subdirectory("${MORIS_CMAKE_DIR}/find_wrappers" find_wrappers)
        install(FILES "${MORIS_CMAKE_DIR}/utilities/moris_macros.cmake" DESTINATION share/utilities)
        add_executable(check main.cpp)
        target_link_libraries(check PRIVATE XTK-lib)
    ''')
    write(source / "xtk.cpp", '''
        #ifndef MORIS_HAVE_GEOMPACK
        #error Geompack target did not propagate its feature definition
        #endif
        extern "C" int geompack_probe(void);
        int xtk_probe() { return geompack_probe(); }
    ''')
    write(source / "main.cpp", '''
        #ifndef MORIS_HAVE_GEOMPACK
        #error Missing transitive Geompack feature definition
        #endif
        int xtk_probe();
        int main() { return xtk_probe() == 17 ? 0 : 1; }
    ''')
    installed = root / "installed"
    run("cmake", "-S", source, "-B", root / "build",
        "-DMORIS_CMAKE_DIR=" + str(cmake_dir), "-DCMAKE_PREFIX_PATH=" + str(prefix),
        "-DMORIS_LIB_GFortran=" + str(runtime), "-DCMAKE_INSTALL_PREFIX=" + str(installed))
    run("cmake", "--build", root / "build", "--target", "install")
    run(root / "build/check")
    consumer = root / "consumer"
    write(consumer / "CMakeLists.txt", '''
        cmake_minimum_required(VERSION 3.17)
        project(GeompackConsumer LANGUAGES CXX)
        find_package(XTK REQUIRED CONFIG)
        add_executable(check main.cpp)
        target_link_libraries(check PRIVATE XTK-lib)
    ''')
    write(consumer / "main.cpp", (source / "main.cpp").read_text())
    run("cmake", "-S", consumer, "-B", root / "consumer-build",
        "-DXTK_DIR=" + str(installed / "share/XTK"), "-DCMAKE_PREFIX_PATH=" + str(prefix),
        "-DMORIS_LIB_GFortran=" + str(runtime))
    run("cmake", "--build", root / "consumer-build")
    run(root / "consumer-build/check")
print("Geompack discovery, feature propagation, runtime linkage, and installed imports passed.")
