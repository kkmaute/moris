# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.

# Linear Algebra Tests

# Sources.
set(TEST_SOURCES
    cl_Matrix.cpp
    cl_Matrix3x1.cpp
    fn_all_true.cpp
    fn_chol_l.cpp
    fn_chol_u.cpp
    fn_comp_abs.cpp
    fn_cond.cpp
    fn_cross.cpp
    fn_ctrans.cpp
    fn_det.cpp
    fn_diag.cpp
    fn_diag_mat.cpp
    fn_dot.cpp
    fn_eig_gen.cpp
    fn_eig_sym.cpp
    fn_eye.cpp
    fn_find_unique.cpp
    fn_find.cpp
    fn_histc.cpp
    fn_intersect.cpp
    fn_inv.cpp
    fn_iscol.cpp
    fn_isempty.cpp
    fn_isfinite.cpp
    fn_isrow.cpp
    fn_issquare.cpp
    fn_isvector.cpp
    fn_linsolve.cpp
    fn_linspace.cpp
    fn_lu.cpp
    fn_mat_to_vec.cpp
    fn_join_vert.cpp
    fn_norm.cpp
    fn_qr.cpp
    fn_r2.cpp
    fn_reshape.cpp
    fn_save_and_load_matrix_binary_file.cpp
    fn_sort.cpp
    fn_sqrtmat.cpp
    fn_sum.cpp
    fn_svd.cpp
    fn_sylvester.cpp
    fn_trans.cpp
    fn_unique.cpp
    fn_vectorize.cpp
    LINALG_Tutorial.cpp
    UT_LINALG_Expressions.cpp
    UT_LINALG_Backend_Parity.cpp
    UT_LINALG_Complex_Parity.cpp
    UT_LINALG_Matrix_API.cpp
    UT_LINALG_Frobenius_Norm.cpp
    UT_LINALG_Function_Edges.cpp
    UT_LINALG_Print.cpp
    UT_LINALG_Small_Products.cpp
    UT_LINALG_Complex_Functions.cpp
    op_div.cpp
    op_elemwise_div.cpp
    op_elemwise_mult.cpp
    op_equal_equal.cpp
    op_greater_equal.cpp
    op_greater.cpp
    op_less_equal.cpp
    op_less.cpp
    op_minus.cpp
    op_move.cpp
    op_not_equal.cpp
    op_plus.cpp
    op_times.cpp
    fn_max.cpp
    test_main.cpp
)

# Test dependencies.
set(TEST_DEPENDENCIES test-libs ${ALG}-lib ${MORIS_BASE_LIBS})

# Test output directory.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${BIN})

# Set test name
set(LINALG_TEST ${LINALG}-test)

# Define the executable and its dependencies.
add_executable(${LINALG_TEST} ${TEST_SOURCES})
target_link_libraries(${LINALG_TEST} PRIVATE ${TEST_DEPENDENCIES})
set_target_properties(${LINALG_TEST} PROPERTIES OUTPUT_NAME ${LINALG_TEST}${EXE_EXT})

# Dense kernels and binary I/O fixtures run independently on each rank.
moris_register_unit_tests(${LINALG_TEST} 1)
