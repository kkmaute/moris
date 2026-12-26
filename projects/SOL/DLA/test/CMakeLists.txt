# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.

# Distributed Linear Algebra Tests

include_directories(DLA_Test_Proxy)

# Sources.
set(TEST_SOURCES
    test_main.cpp
    UT_DLA_Solver_Regression.cpp
    UT_PETSc_Adjoint_Carry.cpp
    cl_Dist_Vector_Test.cpp # > VectorType error
    cl_Linear_Solver_Test.cpp
    cl_Map_Test.cpp
    UT_convert_epetra_to_matrix.cpp
    cl_Sparse_Matrix_Test.cpp
    cl_DLA_Multigrid_Test.cpp
    DLA_Test_Proxy/cl_Solver_Interface_Proxy.cpp
    map.mtx
    matrix.mtx
    vector.mtx
)

if(MORIS_HAVE_PETSC)
    list(APPEND TEST_SOURCES ut_PETSc_BDDC.cpp)
endif()

if(${MORIS_HAVE_SLEPC})
    list(APPEND TEST_SOURCES cl_Eigen_Solver_Slepc.cpp)
endif()

# Test dependencies.
set(TEST_DEPENDENCIES test-libs ${ALG}-lib ${DLA}-lib ${COM}-lib ${MTK}-lib ${PRM}-lib)

# Test output directory.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${BIN})

# Set test name
set(DLA_TEST ${DLA}-test)

# Define the executable and its dependencies.
add_executable(${DLA_TEST} ${TEST_SOURCES})
target_link_libraries(${DLA_TEST} PRIVATE ${TEST_DEPENDENCIES})
set_target_properties(${DLA_TEST} PROPERTIES OUTPUT_NAME ${DLA_TEST}${EXE_EXT})

# Register tests for the configured MPI process counts.
moris_register_unit_tests(${DLA_TEST} ${MORIS_TEST_PROCS})

# Isolate the HDF5 output fixture from the legacy eigensolver cases.
add_test(NAME DLA-Fallback-Output-test-1-procs
         COMMAND ${MORIS_EXECUTE_COMMAND} -n 1 ${VALGRIND} ${VALGRIND_OPTIONS}
                 $<TARGET_FILE:${DLA_TEST}> "[DLAFallbackOutput]"
)
set_tests_properties(DLA-Fallback-Output-test-1-procs PROPERTIES PROCESSORS 1)

# PETSc cannot be initialized again after finalization. Run BDDC in separate
# processes from legacy tests that manage their own PETSc lifetime.
if(MORIS_HAVE_PETSC)
    set(bddc_process_counts 1)
    if(MORIS_HAVE_PARALLEL_TESTS)
        set(bddc_process_counts ${MORIS_TEST_PROCS})
    endif()
    foreach(procs IN LISTS bddc_process_counts)
        add_test(NAME DLA-PETSc-Regression-test-${procs}-procs
                 COMMAND ${MORIS_EXECUTE_COMMAND} -n ${procs} ${VALGRIND} ${VALGRIND_OPTIONS}
                         $<TARGET_FILE:${DLA_TEST}> "[PETScSolverRegression]"
        )
        set_tests_properties(
            DLA-PETSc-Regression-test-${procs}-procs PROPERTIES PROCESSORS ${procs}
        )

        add_test(NAME DLA-BDDC-test-${procs}-procs
                 COMMAND ${MORIS_EXECUTE_COMMAND} -n ${procs} ${VALGRIND} ${VALGRIND_OPTIONS}
                         $<TARGET_FILE:${DLA_TEST}> "[PETSc_BDDC]"
        )
        set_tests_properties(DLA-BDDC-test-${procs}-procs PROPERTIES PROCESSORS ${procs})
    endforeach()
endif()

# Adjoint carry transfers own a separate PETSc lifetime from the legacy tests.
if(MORIS_HAVE_PETSC)
    foreach(procs IN LISTS bddc_process_counts)
        add_test(NAME DLA-PETSc-Adjoint-test-${procs}-procs
                 COMMAND ${MORIS_EXECUTE_COMMAND} -n ${procs} ${VALGRIND} ${VALGRIND_OPTIONS}
                         $<TARGET_FILE:${DLA_TEST}> "[PETScAdjointCarry]"
        )
        set_tests_properties(DLA-PETSc-Adjoint-test-${procs}-procs PROPERTIES PROCESSORS ${procs})
    endforeach()
endif()
