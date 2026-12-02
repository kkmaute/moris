#!/usr/bin/env python3
# Copyright (c) 2026 University of Colorado
# Licensed under the MIT license. See LICENSE.txt in the MORIS root.
"""Check that dense-library imports accept archives and shared libraries."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import textwrap


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(textwrap.dedent(content))


def run(*args, **kwargs):
    subprocess.run([str(arg) for arg in args], check=True, **kwargs)


def main():
    cmake_dir = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(prefix="moris-dense-imports-") as temporary:
        root = Path(temporary)
        source = root / "source"
        write(source / "CMakeLists.txt", r'''
            cmake_minimum_required(VERSION 3.17...4.4)
            project(DenseImportFixture LANGUAGES CXX)
            if(BUILD_TPLS)
                add_library(armadillo arma.cpp)
                add_library(arpack arpack.cpp)
                install(TARGETS armadillo ARCHIVE DESTINATION lib LIBRARY DESTINATION lib)
                install(TARGETS arpack ARCHIVE DESTINATION arpack-lib LIBRARY DESTINATION arpack-lib)
            else()
                set(MORIS moris)
                list(APPEND CMAKE_MODULE_PATH "${MORIS_CMAKE_DIR}/find_modules"
                    "${MORIS_CMAKE_DIR}/find_wrappers")
                include(armadillo_new)
                foreach(imported moris::armadillo ARPACK::arpack)
                    get_target_property(kind ${imported} TYPE)
                    if(NOT kind STREQUAL "UNKNOWN_LIBRARY")
                        message(FATAL_ERROR "${imported} incorrectly assumes a library type")
                    endif()
                endforeach()
                add_executable(check check.cpp)
                target_link_libraries(check PRIVATE moris::armadillo)
                set_target_properties(check PROPERTIES INSTALL_RPATH_USE_LINK_PATH TRUE)
                install(TARGETS check RUNTIME DESTINATION bin)
            endif()
        ''')
        write(source / "arma.cpp", 'extern "C" int mock_arma() { return 19; }\n')
        write(source / "arpack.cpp", 'extern "C" int mock_arpack() { return 23; }\n')
        write(source / "check.cpp", '''
            extern "C" int mock_arma();
            extern "C" int mock_arpack();
            int main() { return mock_arma() + mock_arpack() == 42 ? 0 : 1; }
        ''')
        environment = os.environ.copy()
        for variable in ("LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH", "LD_PRELOAD"):
            environment.pop(variable, None)
        for kind in ("STATIC", "SHARED"):
            prefix = root / (kind + "-tpls")
            tpl_build = root / (kind + "-tpl-build")
            run("cmake", "-S", source, "-B", tpl_build, "-DBUILD_TPLS=ON",
                "-DBUILD_SHARED_LIBS=" + ("ON" if kind == "SHARED" else "OFF"),
                "-DCMAKE_INSTALL_PREFIX=" + str(prefix))
            run("cmake", "--build", tpl_build)
            run("cmake", "--install", tpl_build)
            write(prefix / "lib/cmake/Armadillo/ArmadilloConfig.cmake", '''
                get_filename_component(_prefix "${CMAKE_CURRENT_LIST_DIR}/../../.." ABSOLUTE)
                set(ARMADILLO_LIBRARY_DIRS "${_prefix}/lib")
                set(Armadillo_FOUND TRUE)
            ''')
            build = root / (kind + "-consumer-build")
            install = root / (kind + "-install")
            arpack = next((prefix / "arpack-lib").glob("*arpack*"))
            run("cmake", "-S", source, "-B", build, "-DBUILD_TPLS=OFF",
                "-DMORIS_CMAKE_DIR=" + str(cmake_dir),
                "-DCMAKE_PREFIX_PATH=" + str(prefix), "-DARPACK_LIBRARIES=" + str(arpack),
                "-DCMAKE_INSTALL_PREFIX=" + str(install))
            run("cmake", "--build", build)
            run("cmake", "--install", build)
            moved = root / (kind + "-relocated")
            shutil.move(str(install), str(moved))
            run(moved / "bin/check", env=environment)
    print("Static/shared dense imports and relocated executables passed.")


if __name__ == "__main__":
    main()
