/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Log_Constants.hpp
 *
 */

#ifndef MORIS_LOG_CONSTANTS_HPP_
#define MORIS_LOG_CONSTANTS_HPP_

#include "core.hpp"

#include <string>

/**
 * Macro constants used for formatting the output by
 * the logger and the queries
 *
 */

const moris::sint LOGGER_DEFAULT_SEVERITY_LEVEL = 0;
const moris::uint LOGGER_DEFAULT_DIRECT_OUTPUT  = 3;
const moris::uint LOGGER_FLOAT_PRECISION        = 14;
const moris::uint LOGGER_MAX_NUMEL_MATRIX_PRINT = 32;

const std::string LOGGER_NON_SPECIFIC_ENTITY_TYPE = "NoType";
const std::string LOGGER_ARBITRARY_DESCRIPTOR     = "Arbitrary";
const std::string LOGGER_HEADER_BEGIN             = ">>>>>";
const std::string LOGGER_HEADER_END               = "<<<<<";

const moris::uint QUERY_MAX_COLUMN_WIDTH = 18;

// CMake exports these switches to keep logger behavior consistent in libraries,
// executables, input plugins, and installed consumers on every MPI rank.
#ifdef MORIS_LOGGER_PRINT_TIME
const bool LOGGER_PRINT_TIME = true;
#else
const bool LOGGER_PRINT_TIME = false;
#endif

#ifdef MORIS_LOGGER_PRINT_WALL_TIME
const bool LOGGER_PRINT_WALL_TIME = true;
#else
const bool LOGGER_PRINT_WALL_TIME = false;
#endif

#ifdef MORIS_LOGGER_PRINT_MEMORY_USAGE
const bool LOGGER_PRINT_MEMORY_USAGE = true;
#else
const bool LOGGER_PRINT_MEMORY_USAGE = false;
#endif

#endif /* MORIS_LOG_CONSTANTS_HPP_ */
