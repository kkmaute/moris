# Copyright (c) 2026 University of Colorado
# Licensed under the MIT license. See LICENSE.txt in the MORIS root.

# Public headers must use the same configuration in every component consumer.
# Define this before the modules so static and header-only targets can export it.
add_library(${MORIS}_general INTERFACE)
target_compile_definitions(${MORIS}_general INTERFACE ${MORIS_DEFINITIONS})
target_compile_features(${MORIS}_general INTERFACE cxx_std_17)
