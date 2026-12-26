#!/usr/bin/env python3
"""Check compiler policy and plugin helpers without MORIS third-party libraries.

Run: python3 share/cmake/tests/test_build_configuration.py [path/to/cmake]
"""
from pathlib import Path
import shutil
import shlex
import subprocess
import sys
import tempfile
import textwrap


def run(*args):
    subprocess.run(args, check=True)


def build_and_check_lto(cmake, build, config, workers=2):
    result = subprocess.run(
        [cmake, "--build", str(build), "--config", config, "--parallel", "2", "--verbose"],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    print(result.stdout, end="")
    result.check_returncode()

    compiler, ipo = (build / "compiler-policy.txt").read_text().splitlines()
    expect_limit = compiler == "GNU" and ipo == "1" and config != "Debug"
    links = []
    for line in result.stdout.splitlines():
        if " -o " not in line:
            continue
        arguments = shlex.split(line)
        if "-c" not in arguments:
            links.append(arguments)
    assert len(links) >= 2, "Expected both the executable and shared-plugin link commands"
    for arguments in links:
        flags = [arg for arg in arguments if arg == "-flto" or arg.startswith("-flto=")]
        if expect_limit:
            # CMake can emit -flto=auto first; the final setting controls GCC.
            assert flags and flags[-1] == f"-flto={workers}", arguments
        else:
            assert not any(flag in ("-flto=1", "-flto=2") for flag in flags), arguments


def main():
    cmake = sys.argv[1] if len(sys.argv) > 1 else "cmake"
    cmake_dir = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(prefix="moris-build-policy-") as temporary:
        root = Path(temporary)
        source = root / "source"
        (source / "headers").mkdir(parents=True)
        (source / "extra_headers").mkdir()
        (source / "mpi_headers").mkdir()
        (source / "CMakeLists.txt").write_text(textwrap.dedent('''
            cmake_minimum_required(VERSION 3.17...4.4)
            project(BuildPolicy LANGUAGES C CXX)
            include("${MORIS_CMAKE_DIR}/moris_options.cmake")
            set(MORIS_USE_ARMA OFF)
            set(MORIS_USE_EIGEN ON)
            set(MORIS_USE_OPENBLAS ON)
            include("${MORIS_CMAKE_DIR}/moris_features.cmake")
            # Import the public Eigen policy before directory definitions exist.
            add_library(eigen_usage INTERFACE)
            target_compile_definitions(eigen_usage INTERFACE ${MORIS_EIGEN_COMPILE_DEFINITIONS})
            add_subdirectory(consumer)
            list(TRANSFORM MORIS_DEFINITIONS REPLACE "^-D" "")
            add_compile_definitions(${MORIS_DEFINITIONS}
                MORIS_TEST_EXPECT_BLAS=$<BOOL:${MORIS_USE_EIGEN_BLAS}>
                MORIS_TEST_EXPECT_DEBUG_THRESHOLD=$<AND:$<CONFIG:Debug>,$<BOOL:${MORIS_USE_EIGEN_BLAS}>>
                MORIS_TEST_EXPECT_CPU_TIME=$<BOOL:${MORIS_LOGGER_PRINT_TIME}>
                MORIS_TEST_EXPECT_WALL_TIME=$<BOOL:${MORIS_LOGGER_PRINT_WALL_TIME}>
                MORIS_TEST_EXPECT_MEMORY=$<BOOL:${MORIS_LOGGER_PRINT_MEMORY_USAGE}>)
            include_directories("${MORIS_CMAKE_DIR}/../../projects/MRS/COR/src"
                "${MORIS_CMAKE_DIR}/../../projects/MRS/IOS/src")
            include("${MORIS_CMAKE_DIR}/moris_compiler.cmake")
            file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/compiler-policy.txt" CONTENT
                "${CMAKE_CXX_COMPILER_ID}\\n$<BOOL:${moris_ipo_supported}>\\n")
            include("${MORIS_CMAKE_DIR}/utilities/dynamic_link_input.cmake")
            if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE STREQUAL EXPECTED_CONFIG)
                message(FATAL_ERROR "Unexpected build configuration: ${CMAKE_BUILD_TYPE}")
            endif()
            if(NOT CMAKE_CXX_FLAGS STREQUAL "-DUSER_CMAKE_FLAG=7")
                message(FATAL_ERROR "The toolchain/user flags were overwritten")
            endif()
            if(MORIS_CXX_FLAGS MATCHES "\\\\$<")
                message(FATAL_ERROR "Legacy compiler flags contain a generator expression")
            endif()
            add_library(payload STATIC payload.cpp)
            set(MORIS moris)
            add_library(moris::mpi INTERFACE IMPORTED)
            set_target_properties(moris::mpi PROPERTIES
                INTERFACE_INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/mpi_headers")
            # A static archive must remain usable from a shared plugin.
            set(plugin_includes "${CMAKE_CURRENT_SOURCE_DIR}/headers" "${CMAKE_CURRENT_SOURCE_DIR}/extra_headers")
            # Production callers expand lists; verify directories beyond the first.
            dynamic_link_input(input_plugin policy_plugin plugin.cpp ${plugin_includes})
            target_link_libraries(input_plugin PRIVATE payload)
            add_executable(check main.cpp)
            target_link_libraries(check PRIVATE input_plugin)
        '''))
        (source / "backend_contract.hpp").write_text(textwrap.dedent('''
            #if EIGEN_MAX_ALIGN_BYTES != 32 || EIGEN_MAX_STATIC_ALIGN_BYTES != 32
            #error Inconsistent Eigen ABI contract
            #endif
            #if MORIS_TEST_EXPECT_BLAS != defined(EIGEN_USE_BLAS)
            #error Incorrect Eigen BLAS configuration
            #endif
            #if MORIS_TEST_EXPECT_DEBUG_THRESHOLD
            #if !defined(EIGEN_GEMM_TO_COEFFBASED_THRESHOLD) || EIGEN_GEMM_TO_COEFFBASED_THRESHOLD != 0
            #error Debug Eigen products must use BLAS
            #endif
            #elif defined(EIGEN_GEMM_TO_COEFFBASED_THRESHOLD)
            #error Native Eigen product threshold must be preserved
            #endif
        '''))
        (source / "logger_contract.hpp").write_text(textwrap.dedent('''
            #include "Log_Constants.hpp"
            static_assert(LOGGER_PRINT_TIME == MORIS_TEST_EXPECT_CPU_TIME,
                "Incorrect logger CPU timing configuration");
            static_assert(LOGGER_PRINT_WALL_TIME == MORIS_TEST_EXPECT_WALL_TIME,
                "Incorrect logger wall timing configuration");
            static_assert(LOGGER_PRINT_MEMORY_USAGE == MORIS_TEST_EXPECT_MEMORY,
                "Incorrect logger memory configuration");
        '''))
        (source / "consumer").mkdir()
        (source / "consumer/CMakeLists.txt").write_text(textwrap.dedent('''
            add_library(external_consumer OBJECT consumer.cpp)
            target_link_libraries(external_consumer PRIVATE eigen_usage)
            target_compile_definitions(external_consumer PRIVATE
                MORIS_TEST_EXPECT_BLAS=$<BOOL:${MORIS_USE_EIGEN_BLAS}>
                MORIS_TEST_EXPECT_DEBUG_THRESHOLD=$<AND:$<CONFIG:Debug>,$<BOOL:${MORIS_USE_EIGEN_BLAS}>>)
        '''))
        (source / "consumer/consumer.cpp").write_text('#include "../backend_contract.hpp"\nint external_contract = 0;\n')
        (source / "headers/value.hpp").write_text("int value();\nint plugin_value();\n")
        (source / "extra_headers/extra.hpp").write_text('#include "value.hpp"\n')
        (source / "mpi_headers/mpi.h").write_text('// Stand-in for MPI usage requirements.\n')
        (source / "payload.cpp").write_text(textwrap.dedent('''
            #include <optional>
            #include "backend_contract.hpp"
            #include "logger_contract.hpp"
            #if USER_CMAKE_FLAG != 7 || USER_MORIS_FLAG != 11
            #error Missing user-supplied compiler flags
            #endif
            int payload = 40;
            int value() { return std::optional<int>(payload).value() + 2; }
        '''))
        (source / "plugin.cpp").write_text('#include "backend_contract.hpp"\n#include "logger_contract.hpp"\n#include "extra.hpp"\n#include <mpi.h>\nint plugin_value() { return value(); }\n')
        (source / "main.cpp").write_text('int plugin_value();\nint main() { return plugin_value() == 42 ? 0 : 1; }\n')
        cases = [
            ("debug", "Debug", ["-DCMAKE_BUILD_TYPE=Debug", "-DMORIS_USE_LTO=OFF"]),
            ("debug-ipo-enabled", "Debug", ["-DCMAKE_BUILD_TYPE=Debug", "-DMORIS_USE_LTO=ON"]),
            ("debug-native-eigen", "Debug", ["-DCMAKE_BUILD_TYPE=Debug", "-DMORIS_USE_LTO=OFF", "-DMORIS_USE_EIGEN_BLAS=OFF", "-DMORIS_LOGGER_PRINT_TIME=ON"]),
            ("symbolic", "Debug", ["-DMORIS_HAVE_SYMBOLIC=ON", "-DMORIS_HAVE_SYMBOLIC_STRONG=ON", "-DMORIS_LOGGER_PRINT_WALL_TIME=ON"]),
            ("release-ipo", "Release", ["-DCMAKE_BUILD_TYPE=Release", "-DMORIS_USE_LTO=ON", "-DMORIS_LOGGER_PRINT_MEMORY_USAGE=ON"]),
            ("release-ipo-one-worker", "Release", ["-DCMAKE_BUILD_TYPE=Release", "-DMORIS_USE_LTO=ON", "-DMORIS_LTO_JOBS=1"]),
            ("relwithdebinfo-ipo", "RelWithDebInfo", ["-DCMAKE_BUILD_TYPE=RelWithDebInfo", "-DMORIS_USE_LTO=ON"]),
            ("minsizerel-ipo", "MinSizeRel", ["-DCMAKE_BUILD_TYPE=MinSizeRel", "-DMORIS_USE_LTO=ON"]),
            ("release-no-ipo", "Release", ["-DCMAKE_BUILD_TYPE=Release", "-DMORIS_USE_LTO=OFF"]),
        ]
        if shutil.which("ninja"):
            cases.append(("multi-config", "Release", ["-G", "Ninja Multi-Config", "-DMORIS_USE_LTO=OFF",
                "-DMORIS_LOGGER_PRINT_TIME=ON", "-DMORIS_LOGGER_PRINT_WALL_TIME=ON", "-DMORIS_LOGGER_PRINT_MEMORY_USAGE=ON"]))
        for name, config, options in cases:
            build = root / name
            run(cmake, "-S", str(source), "-B", str(build),
                "-DMORIS_CMAKE_DIR=" + str(cmake_dir),
                # This standalone fixture supplies no MORIS shared-library target.
                "-DMORIS_HAVE_SHARED=OFF",
                "-DCMAKE_CXX_FLAGS=-DUSER_CMAKE_FLAG=7",
                "-DMORIS_CXX_FLAGS=-DUSER_MORIS_FLAG=11",
                "-DEXPECTED_CONFIG=" + config, *options)
            build_and_check_lto(cmake, build, config, workers=1 if name == "release-ipo-one-worker" else 2)
            executable = build / config / "check" if name == "multi-config" else build / "check"
            run(str(executable))
            if name == "release-ipo":
                # Cache reuse must update the worker cap and remove disabled reporting.
                run(cmake, "-S", str(source), "-B", str(build),
                    "-DMORIS_LOGGER_PRINT_MEMORY_USAGE=OFF", "-DMORIS_LTO_JOBS=1")
                build_and_check_lto(cmake, build, config, workers=1)
                run(str(executable))

        for invalid in ("0", "-1", "auto", "1.5", ""):
            result = subprocess.run(
                [cmake, "-S", str(source), "-B", str(root / "invalid-workers"),
                 "-DMORIS_CMAKE_DIR=" + str(cmake_dir), "-DMORIS_LTO_JOBS=" + invalid],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
            assert result.returncode != 0, f"Accepted invalid MORIS_LTO_JOBS={invalid!r}"
            assert "MORIS_LTO_JOBS must be a positive integer" in result.stdout, result.stdout
    print("Compiler flags, C++17, PIC, IPO worker limits, configurations, logger options, and plugin include checks passed.")


if __name__ == "__main__":
    main()
