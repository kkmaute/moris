#!/usr/bin/env python3
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
"""Build and consume relocated component packages in static/shared and OpenMP modes."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import textwrap


def run(*args):
    subprocess.run(args, check=True)


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(textwrap.dedent(text))


def main():
    cmake_dir = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(prefix="moris-package-test-") as temporary:
        root = Path(temporary)
        # CI uses a small API-compatible stand-in; a local prefix can exercise
        # the real profiler without making the basic regression depend on it.
        profiling_prefix = os.environ.get("MORIS_TEST_GPERFTOOLS_PREFIX")
        if not profiling_prefix:
            mock = root / "profiler"
            write(mock / "CMakeLists.txt", '''
                cmake_minimum_required(VERSION 3.17)
                project(Profiler LANGUAGES CXX)
                add_library(tcmalloc_and_profiler SHARED profiler.cpp)
                install(TARGETS tcmalloc_and_profiler LIBRARY DESTINATION lib)
                install(FILES profiler.h DESTINATION include/gperftools)
            ''')
            write(mock / "profiler.h", 'extern "C" int ProfilerStart(const char*);\nextern "C" void ProfilerStop();\n')
            write(mock / "profiler.cpp", 'extern "C" int ProfilerStart(const char*) { return 1; }\nextern "C" void ProfilerStop() {}\n')
            profiling_prefix = str(root / "profiler-install")
            run("cmake", "-S", str(mock), "-B", str(root / "profiler-build"),
                "-DCMAKE_INSTALL_PREFIX=" + profiling_prefix)
            run("cmake", "--build", str(root / "profiler-build"))
            run("cmake", "--install", str(root / "profiler-build"))
        source = root / "source"
        write(source / "CMakeLists.txt", '''
            cmake_minimum_required(VERSION 3.17)
            project(Packages VERSION 1.0.0 LANGUAGES CXX)
            set(CMAKE_CXX_STANDARD 17)
            set(MORIS moris)
            set(MORIS_VERSION 1.0.0)
            set(MORIS_VERSION_MAJOR 1)
            set(CONFIG_BUILD_DIR "${CMAKE_BINARY_DIR}/cmake")
            set(CONFIG_INSTALL_DIR share)
            set(LIB_INSTALL_DIR lib)
            set(EXE_INSTALL_DIR bin)
            set(MORIS_SOURCE_DIRS XTK CNT COR)
            include("${MORIS_CMAKE_DIR}/moris_options.cmake")
            include("${MORIS_CMAKE_DIR}/moris_features.cmake")
            include("${MORIS_CMAKE_DIR}/moris_configuration.cmake")
            include("${MORIS_CMAKE_DIR}/utilities/moris_shared.cmake")
            include("${MORIS_CMAKE_DIR}/utilities/moris_package.cmake")
            if(MORIS_USE_OPENMP)
                find_package(OpenMP REQUIRED COMPONENTS CXX)
            endif()
            set(MORIS_TPL_DIR "${MORIS_CMAKE_DIR}/find_wrappers")
            list(APPEND CMAKE_MODULE_PATH "${MORIS_CMAKE_DIR}/find_modules")
            set(XTK_TPL_DEPENDENCIES gperftools)
            set(CNT_TPL_DEPENDENCIES gperftools)
            include("${MORIS_TPL_DIR}/gperftools_new.cmake")
            moris_initialize_shared_library()
            foreach(component IN ITEMS XTK CNT)
                set(${component}_CONFIG_BUILD_DIR "${CONFIG_BUILD_DIR}/${component}")
                set(${component}_CONFIG_INSTALL_DIR "share/${component}")
                moris_add_module(${component}-lib ${component}_TARGET ${component}.cpp)
                target_include_directories(${${component}_TARGET} PUBLIC
                    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/headers>"
                    "$<INSTALL_INTERFACE:include>")
                target_link_libraries(${${component}_TARGET} PUBLIC moris::gperftools)
                if(MORIS_USE_OPENMP)
                    target_link_libraries(${${component}_TARGET} PUBLIC OpenMP::OpenMP_CXX)
                endif()
                install(TARGETS ${component}-lib EXPORT ${component}Targets ARCHIVE DESTINATION lib)
                install(EXPORT ${component}Targets DESTINATION share/${component})
            endforeach()
            target_link_libraries(${XTK_TARGET} PUBLIC CNT-lib)
            target_link_libraries(${CNT_TARGET} PUBLIC XTK-lib)
            moris_install_component_package(XTK TARGET ${XTK_TARGET} DEPENDENCIES CNT-lib TPLS gperftools)
            moris_install_component_package(CNT TARGET ${CNT_TARGET} DEPENDENCIES XTK-lib TPLS gperftools)
            # Header-only components need the public contract without depending
            # on a compiled component that could supply it transitively.
            set(COR_CONFIG_BUILD_DIR "${CONFIG_BUILD_DIR}/COR")
            set(COR_CONFIG_INSTALL_DIR share/COR)
            add_library(COR-lib INTERFACE)
            target_include_directories(COR-lib INTERFACE
                "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/headers>"
                "$<INSTALL_INTERFACE:include>")
            moris_install_component_package(COR TARGET COR-lib DEPENDENCIES TPLS)
            install(TARGETS COR-lib EXPORT CORTargets)
            install(EXPORT CORTargets DESTINATION share/COR)
            moris_finalize_shared_library()
            get_property(MORIS_INSTALLED_COMPONENTS GLOBAL PROPERTY MORIS_INSTALLED_COMPONENTS)
            get_property(MORIS_INSTALLED_COMPONENT_DIRS GLOBAL PROPERTY MORIS_INSTALLED_COMPONENT_DIRS)
            configure_package_config_file("${MORIS_CMAKE_DIR}/morisConfig.cmake.in"
                "${CONFIG_BUILD_DIR}/moris/morisConfig.cmake"
                INSTALL_DESTINATION share/moris PATH_VARS CONFIG_INSTALL_DIR)
            install(FILES "${CONFIG_BUILD_DIR}/moris/morisConfig.cmake" DESTINATION share/moris)
            install(TARGETS moris_general EXPORT morisTargets)
            install(EXPORT morisTargets DESTINATION share/moris)
            install(DIRECTORY headers/ DESTINATION include)
            install(FILES "${MORIS_CMAKE_DIR}/find_modules/FindGperftools.cmake" DESTINATION share/find_modules)
            install(FILES "${MORIS_CMAKE_DIR}/find_wrappers/gperftools_new.cmake" DESTINATION share/find_wrappers)
            install(FILES "${MORIS_CMAKE_DIR}/utilities/moris_macros.cmake" DESTINATION share/utilities)
        ''')
        repository = cmake_dir.parents[1]
        for name in ("core.hpp", "common.hpp", "moris_typedefs.hpp"):
            destination = source / "headers" / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(repository / "projects/MRS/COR/src" / name, destination)
        shutil.copy2(repository / "projects/MRS/IOS/src/Log_Constants.hpp", source / "headers")
        write(source / "headers/configuration.hpp", '''
            #include "Log_Constants.hpp"
            inline int configuration() {
                int result = sizeof(moris::uint);
                result += LOGGER_PRINT_TIME ? 8 : 0;
                result += LOGGER_PRINT_WALL_TIME ? 16 : 0;
                result += LOGGER_PRINT_MEMORY_USAGE ? 32 : 0;
            #ifdef MORIS_HAVE_DEBUG
                result += 64;
            #endif
                return result;
            }
            int library_configuration();
        ''')
        write(source / "XTK.cpp", '#include "configuration.hpp"\nint cnt();\nint xtk() { return cnt() + 2; }\nint library_configuration() { return configuration(); }\n')
        write(source / "CNT.cpp", 'int cnt() { return 40; }\n')
        consumer = root / "consumer"
        write(consumer / "CMakeLists.txt", '''
            cmake_minimum_required(VERSION 3.17)
            project(Consumer LANGUAGES CXX)
            set(CMAKE_CXX_STANDARD 11)
            if(ONLY_HEADER)
                find_package(COR REQUIRED CONFIG)
                add_executable(check_header header.cpp)
                target_compile_definitions(check_header PRIVATE EXPECTED_CONFIG=${EXPECTED_CONFIG})
                target_link_libraries(check_header PRIVATE COR-lib)
                return()
            endif()
            if(CHECK_MISSING)
                find_package(moris REQUIRED COMPONENTS Missing)
                message(FATAL_ERROR "Accepted missing required component")
            endif()
            # A standalone XTK import must discover OpenMP and libmoris itself.
            find_package(XTK REQUIRED CONFIG)
            if(EXPECT_OPENMP AND NOT TARGET OpenMP::OpenMP_CXX)
                message(FATAL_ERROR "Missing OpenMP dependency")
            endif()
            find_package(moris REQUIRED COMPONENTS CNT)
            find_package(moris REQUIRED COMPONENTS XTK)
            find_package(moris REQUIRED OPTIONAL_COMPONENTS Missing)
            if(moris_Missing_FOUND)
                message(FATAL_ERROR "Accepted missing optional component")
            endif()
            find_package(moris REQUIRED)
            if(NOT TARGET moris::CNT OR NOT TARGET moris::XTK)
                message(FATAL_ERROR "Repeated package lookup lost components")
            endif()
            # Each public entry point must carry the same header configuration.
            foreach(entry IN ITEMS XTK-lib moris::XTK moris::all_libs)
                string(REPLACE "::" "_" executable "check_${entry}")
                add_executable(${executable} main.cpp)
                target_compile_definitions(${executable} PRIVATE EXPECTED_CONFIG=${EXPECTED_CONFIG})
                target_link_libraries(${executable} PRIVATE ${entry})
            endforeach()
        ''')
        write(consumer / "main.cpp", '#include <gperftools/profiler.h>\n#include "configuration.hpp"\nint xtk();\nint main() { if (!ProfilerStart("consumer.prof")) return 2; ProfilerStop(); return xtk() == 42 && configuration() == EXPECTED_CONFIG && library_configuration() == EXPECTED_CONFIG ? 0 : 1; }\n')
        write(consumer / "header.cpp", '#include "configuration.hpp"\nint main() { return configuration() == EXPECTED_CONFIG ? 0 : 1; }\n')
        for shared in ("OFF", "ON"):
            for openmp in ("OFF", "ON"):
                case = root / ("shared-" + shared + "-openmp-" + openmp)
                build, prefix = case / "build", case / "install"
                run("cmake", "-S", str(source), "-B", str(build),
                    "-DMORIS_CMAKE_DIR=" + str(cmake_dir),
                    "-DCMAKE_INSTALL_PREFIX=" + str(prefix),
                    "-DCMAKE_PREFIX_PATH=" + profiling_prefix,
                    "-DMORIS_HAVE_SHARED=" + shared, "-DMORIS_USE_OPENMP=" + openmp,
                    "-DMORIS_HAVE_DEBUG=" + openmp,
                    "-DMORIS_LOGGER_PRINT_TIME=" + openmp,
                    "-DMORIS_LOGGER_PRINT_WALL_TIME=" + openmp,
                    "-DMORIS_LOGGER_PRINT_MEMORY_USAGE=" + openmp)
                run("cmake", "--build", str(build), "--parallel", "2")
                run("cmake", "--install", str(build))
                relocated = case / "relocated"
                prefix.rename(relocated)
                consumer_build = case / "consumer"
                run("cmake", "-S", str(consumer), "-B", str(consumer_build),
                    "-DCMAKE_PREFIX_PATH=" + str(relocated) + ";" + profiling_prefix,
                    "-DEXPECT_OPENMP=" + openmp,
                    "-DEXPECTED_CONFIG=" + str(124 if openmp == "ON" else 4))
                run("cmake", "--build", str(consumer_build), "--parallel", "2")
                for entry in ("XTK-lib", "moris_XTK", "moris_all_libs"):
                    subprocess.run([str(consumer_build / ("check_" + entry))], cwd=str(consumer_build), check=True)
                header_build = case / "header-consumer"
                run("cmake", "-S", str(consumer), "-B", str(header_build),
                    "-DCMAKE_PREFIX_PATH=" + str(relocated) + ";" + profiling_prefix,
                    "-DONLY_HEADER=ON", "-DEXPECTED_CONFIG=" + str(124 if openmp == "ON" else 4))
                run("cmake", "--build", str(header_build), "--parallel", "2")
                subprocess.run([str(header_build / "check_header")], cwd=str(header_build), check=True)
                result = subprocess.run(
                    ["cmake", "-S", str(consumer), "-B", str(case / "missing"),
                     "-DCMAKE_PREFIX_PATH=" + str(relocated) + ";" + profiling_prefix, "-DCHECK_MISSING=ON"],
                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
                assert result.returncode and "Accepted missing" not in result.stdout, result.stdout
    print("Static/shared packages, profiling, OpenMP, relocation, cycles, and component lookup checks passed.")


if __name__ == "__main__":
    main()
