#!/usr/bin/env python3
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
"""Check serial fallback, MPI counts, commands, and CTest resource accounting."""
import json
import shutil
from pathlib import Path
import subprocess
import tempfile

cmake_dir = Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix="moris-registration-") as temporary:
    root = Path(temporary)
    (root / "main.cpp").write_text("int main() { return 0; }\n")
    (root / "CMakeLists.txt").write_text('''
cmake_minimum_required(VERSION 3.17)
project(Registration LANGUAGES CXX)
enable_testing()
include("${MORIS_CMAKE_DIR}/utilities/moris_testing.cmake")
set(MORIS_EXECUTE_COMMAND "${CMAKE_COMMAND}")
add_executable(COM-test main.cpp)
moris_register_unit_tests(COM-test 1 2 4)
add_executable(HMR-test main.cpp)
moris_register_unit_tests(HMR-test 1 2 4 12)
''')
    for parallel in ("ON", "OFF", "ON"):
        build = root / "build"
        subprocess.run(["cmake", "-S", str(root), "-B", str(build),
                        "-DMORIS_CMAKE_DIR=" + str(cmake_dir),
                        "-DMORIS_HAVE_PARALLEL_TESTS=" + parallel], check=True,
                       stdout=subprocess.PIPE)
        # CTest resolves target paths only after executables have been built.
        subprocess.run(["cmake", "--build", str(build)], check=True, stdout=subprocess.PIPE)
        result = subprocess.check_output(["ctest", "--test-dir", str(build), "--show-only=json-v1"])
        tests = json.loads(result)["tests"]
        expected = {module + "-test-" + str(n) + "-procs": n
                    for module, counts in (("COM", (1, 2, 4)), ("HMR", (1, 2, 4, 12)))
                    for n in (counts if parallel == "ON" else (1,))}
        assert {t["name"] for t in tests} == set(expected), tests
        for test in tests:
            count = expected[test["name"]]
            assert Path(test["command"][0]).name == "cmake", test
            assert test["command"][1:3] == ["-n", str(count)], test
            properties = {p["name"]: p["value"] for p in test["properties"]}
            assert properties.get("PROCESSORS", 1) == count, properties
print("Serial fallback, MPI registration, cache transitions, and processor counts passed.")

# Configure the actual EXA registrations with lightweight TPL/target stubs.
with tempfile.TemporaryDirectory(prefix="moris exa registration-") as temporary:
    root = Path(temporary)
    (root / "tpl").mkdir()
    (root / "tpl/trilinos_new.cmake").write_text("# No TPL discovery needed for registration.\n")
    (root / "petsc").mkdir()
    (root / "CMakeLists.txt").write_text('''
cmake_minimum_required(VERSION 3.17)
project(ExampleRegistration LANGUAGES CXX)
enable_testing()
include("${MORIS_SOURCE_DIR}/share/cmake/utilities/moris_testing.cmake")
include("${MORIS_SOURCE_DIR}/projects/EXA/example_test_helpers.cmake")
set(MORIS_EXECUTE_COMMAND "${CMAKE_COMMAND}")
set(MORIS_PACKAGE_DIR "${MORIS_SOURCE_DIR}/projects")
set(MORIS_TPL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/tpl")
set(PETSC_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/petsc")
set(BIN bin)
set(EXE_EXT .exe)
function(dynamic_link_input target output source)
    add_library(${target} SHARED "${source}")
endfunction()
add_subdirectory("${MORIS_SOURCE_DIR}/projects/EXA/structure/linear/Thick_Pressure_Vessel" vessel)
add_subdirectory("${MORIS_SOURCE_DIR}/projects/EXA/structure/linear/bddc" bddc)
''')
    repository = cmake_dir.parents[1]
    for petsc, parallel, mumps in ((True, True, True), (True, False, True),
                                   (True, True, False), (False, True, False),
                                   (False, False, False)):
        (root / "petsc/petscconf.h").write_text("#define PETSC_HAVE_MUMPS 1\n" if mumps else "// No MUMPS\n")
        build = root / ("build-" + str(int(petsc)) + str(int(parallel)) + str(int(mumps)))
        subprocess.run(["cmake", "-S", str(root), "-B", str(build),
                        "-DMORIS_SOURCE_DIR=" + str(repository),
                        "-DMORIS_HAVE_PETSC=" + ("ON" if petsc else "OFF"),
                        "-DMORIS_HAVE_PARALLEL_TESTS=" + ("ON" if parallel else "OFF")],
                       check=True, stdout=subprocess.PIPE)
        # Placeholder executables let CTest resolve direct target commands without
        # building the numerical examples or discovering their real TPLs.
        for relative in ("vessel/bin/Main_Thick_Pressure_Vessel.exe",
                         "bddc/bin/Main_BDDC_Benchmark.exe"):
            executable = build / relative
            executable.parent.mkdir(parents=True, exist_ok=True)
            executable.write_text("#!/bin/sh\nexit 0\n")
            executable.chmod(0o755)
        result = subprocess.check_output(["ctest", "--test-dir", str(build), "--show-only=json-v1"])
        tests = json.loads(result)["tests"]
        expected = {}
        for count in ((1, 4) if parallel else (1,)):
            cases = ["Pressure_Vessel_3D_Linear", "Pressure_Vessel_3D_Immersed_Linear"]
            if count == 4:
                cases.append("Pressure_Vessel_3D_Immersed_Quadratic")
            for case in cases:
                expected["Thick_Pressure_Vessel-" + case + "-" + str(count) + "-procs"] = (
                    count, "vessel", case, "amesos")
            if petsc and (count == 1 or mumps):
                for example in ("Pressure_Vessel_3D", "Pressure_Vessel_3D_Immersed"):
                    case = example + "_BDDC"
                    expected["Thick_Pressure_Vessel-" + case + "-" + str(count) + "-procs"] = (
                        count, "vessel", case, "bddc")
        if petsc:
            for dimension, example, parallel_count in ((2, "BDDC_Plane_Stress", 4),
                                                        (3, "BDDC_Elasticity_3D", 8)):
                for count in ((1, parallel_count) if parallel and mumps else (1,)):
                    variants = {"homogeneous": "", "jump": "_Jump"}
                    if count > 1:
                        variants.update({"corners": "_Corners", "aij": "_AIJ"})
                    for variant, suffix in variants.items():
                        name = "EXA-structure-linear-bddc-{}D-{}-{}-procs".format(dimension, variant, count)
                        expected[name] = (count, "bddc", example + suffix, "bddc")
        assert {test["name"] for test in tests} == set(expected), tests
        directories = set()
        for test in tests:
            count, family, case, solver = expected[test["name"]]
            properties = {p["name"]: p["value"] for p in test["properties"]}
            assert properties.get("PROCESSORS", 1) == count, properties
            assert "TIMEOUT" not in properties, properties
            assert solver in properties["LABELS"], properties
            if family == "vessel":
                assert "pressure_vessel" in properties["LABELS"], properties
            executable = "Main_Thick_Pressure_Vessel.exe" if family == "vessel" else "Main_BDDC_Benchmark.exe"
            assert test["command"] == [shutil.which("cmake"),
                                        "-n", str(count), str(build / family / "bin" / executable), case], test
            directory = Path(properties["WORKING_DIRECTORY"])
            assert directory == build / family / "cases" / test["name"], directory
            assert directory.is_dir(), directory
            assert directory not in directories, directory
            directories.add(directory)
print("Individual EXA cases preserve Catch filters, separate timings/outputs, MPI slots, no explicit timeouts, and PETSc/MUMPS gating.")
