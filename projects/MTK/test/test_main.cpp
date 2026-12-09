/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * test_main.cpp
 *
 */

#define CATCH_CONFIG_RUNNER
#include <catch.hpp>

// ArborX contact tests share one Kokkos lifetime for the entire test session.
#ifdef MORIS_HAVE_ARBORX
#include <Kokkos_Core.hpp>
#endif

// MORIS header files.
#include "cl_Communication_Manager.hpp"    // COM/src
#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"    // MRS/IOS/src

moris::Comm_Manager gMorisComm;
moris::Logger       gLogger;

int main(
        int   aArgc,
        char *aArgv[] )
{
    // Initialize Moris global communication manager
    gMorisComm.initialize( &aArgc, &aArgv );

    // Severity level 0 - all outputs
    gLogger.initialize( 0 );

#ifdef MORIS_HAVE_ARBORX
    Kokkos::initialize( aArgc, aArgv );
#endif

    // Run Tests
    int result = Catch::Session().run( aArgc, aArgv );

#ifdef MORIS_HAVE_ARBORX
    Kokkos::finalize();
#endif

    // finalize moris global communication manager
    gMorisComm.finalize();

    return result;
}
