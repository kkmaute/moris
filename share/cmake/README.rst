MORIS CMake build configuration
==============================

The top-level ``CMakeLists.txt`` coordinates the build. Configuration is split
by responsibility so changes to compiler policy do not require editing package
selection or installation rules:

* ``moris_options.cmake`` declares the public cache options and their defaults.
* ``moris_paths.cmake`` defines the established build and installation layout.
* ``moris_features.cmake`` validates numerical backends and defines feature macros.
* ``moris_configuration.cmake`` publishes the common public header configuration.
* ``moris_compiler.cmake`` handles C++17, warnings, PIC, IPO/LTO, and instrumentation.
* ``moris_runtime.cmake`` locates the runtime libraries needed by existing TPLs.
* ``moris_packages.cmake`` selects modules, tests, examples, and Valgrind commands.
* ``moris_modules.cmake`` lists module selectors and documented ALL exclusions.
* ``moris_install.cmake`` exports the top-level package configuration.
* ``utilities/moris_package.cmake`` generates every installed component package
  from ``morisComponentConfig.cmake.in``.
* ``utilities/moris_shared.cmake`` assembles the optional monolithic shared library.
* ``utilities/moris_testing.cmake`` registers unit tests, MPI process counts, and individual example launches.

Compatibility
-------------

CMake 3.17 remains the minimum. The policy range is updated through CMake 4.4.
Existing ``MORIS_*`` and ``BUILD_*`` option names remain supported.
``BUILD_ALL`` and ``BUILD_NONE`` retain their existing one-shot cache behavior.

Module selection
----------------

``BUILD_ALL=ON`` enables maintained modules (including MIG), the main executable,
and examples. GUI requires Qt6 and remains opt-in; an explicit ``BUILD_GUI=ON``
is preserved. Tutorials and the standalone SDF executable also remain opt-in.
MOD is disabled in this checkout, and no standalone STK module exists, so ALL
disables those two selectors.
``BUILD_STK`` does not control the STK dependency supplied by Trilinos.

``BUILD_NONE=ON`` disables all module executable/test selectors, the main
executable, the SDF executable, tutorials, and examples. Required core libraries
are still built.
Both controls reset to OFF after configuration; enabling both is an error.
Individual ``BUILD_<module>`` selectors can be changed on later configurations.
``MORIS_USE_TESTS`` remains the master switch for unit-test compilation.

``BUILD_SDF_EXE=ON`` builds and installs the standalone ``sdf`` executable and
selects its required libraries. It defaults to OFF, independently of
``BUILD_SDF`` (SDF unit tests) and ``BUILD_ALL``. The SDF library remains available
to dependent modules when the executable is disabled.

``MORIS_USE_EXAMPLES`` is the canonical examples option. ``BUILD_EXA`` is a
synchronized legacy alias: it initializes a fresh cache if the canonical option
is absent, and subsequent alias edits are accepted when the canonical value has
not changed. A changed canonical option takes precedence.

Installed packages
------------------

All component packages use the same generation helper, including header-only
components and XTK. It handles component dependencies, static dependency cycles,
OpenMP discovery, and the shared-library import while preserving package names
and installation directories. Module files retain target and header installation.

``find_package(moris REQUIRED COMPONENTS XTK)`` selects installed library
components; omitting COMPONENTS imports all installed library packages. Missing
required components fail discovery, while missing OPTIONAL_COMPONENTS are allowed.
Repeated lookups may add components. Executables and examples are not advertised
as installed library components.

Direct component targets and ``moris::all_libs`` propagate the same public
configuration, including identifier types, runtime checks, backend ABI settings,
and logger reporting. Header-only components carry these requirements too.
Consumers may use ``project(Client LANGUAGES CXX)``; MPI discovery requests C
support only when C is enabled in that project.

Build compatibility
-------------------

Select compilers with a toolchain file, ``CMAKE_C_COMPILER`` /
``CMAKE_CXX_COMPILER``, or ``CC`` / ``CXX`` before the first configuration.
The legacy ``MORIS_C_COMPILER`` / ``MORIS_CXX_COMPILER`` aliases are accepted
when the corresponding standard CMake compiler variable is unset. Compiler
selection is never changed by dependency discovery after ``project()``.

Standard CMake flags are preserved. ``MORIS_CXX_FLAGS`` supplies additional
project flags. Single-configuration builds default to Release unless a build
type is supplied. ``MORIS_HAVE_SYMBOLIC`` retains its Debug selection;
``MORIS_HAVE_DEBUG`` independently controls MORIS runtime checks.

Logger reporting can be selected independently with
``MORIS_LOGGER_PRINT_TIME`` (CPU time), ``MORIS_LOGGER_PRINT_WALL_TIME``
(elapsed wall time), and ``MORIS_LOGGER_PRINT_MEMORY_USAGE`` (resident memory).
All three default to ``OFF``. To enable all reporting in an existing build::

    cmake -S . -B build_opt \
        -DMORIS_LOGGER_PRINT_TIME=ON \
        -DMORIS_LOGGER_PRINT_WALL_TIME=ON \
        -DMORIS_LOGGER_PRINT_MEMORY_USAGE=ON
    cmake --build build_opt --parallel 4

These are compile-time settings; rebuild after changing them. They propagate to
input plugins and installed consumers through the build's public definitions.
Memory output distinguishes process peak RSS from sampled current RSS and
reports totals and rank extrema in MiB (the output label is ``MB``). The total
peak is the sum of rank-local high-water marks, which need not occur together.
Reporting adds MPI reductions and output overhead; keep the settings identical
when comparing performance measurements. CTest's overall test durations remain
available with these options disabled.

``MORIS_USE_LTO`` uses CMake's IPO capability check and compiler-specific tools
for optimized configurations. For GNU builds, ``MORIS_LTO_JOBS`` limits LTO
workers per link and defaults to ``2``. Set it to a positive integer, for example
``-DMORIS_LTO_JOBS=2``, to permit two workers in each link. This retains LTO
optimization while avoiding GCC's automatic CPU-count fallback when the link
wrapper cannot access GNU Make's jobserver. The limit applies to Release,
RelWithDebInfo, and MinSizeRel when IPO is available; other compilers retain their
native IPO behavior. With ``make -j3`` and ``MORIS_LTO_JOBS=2``, three concurrent
links can therefore launch up to six LTO workers. Debug and LTO-disabled builds
receive no worker-limit flag.

After an existing build finishes, reconfigure it to activate the limit::

    cmake -S . -B build_opt -DMORIS_LTO_JOBS=2
    cmake --build build_opt --parallel 3

Static libraries remain position-independent because input-file plugins can link
them. MPI remains a build dependency in
serial mode because current logger headers use MPI directly; the
``MORIS_HAVE_PARALLEL`` definition still controls MORIS parallel behavior.

Static archives keep their per-package output directories. Shared mode produces
``lib/libmoris.so`` (or the platform equivalent) while preserving public component
target names. Installation retains the existing package and header directories.
External libraries are not bundled into the installation.

Set the environment variable ``ZLIB_DIR`` to the zlib installation prefix used
by the dependency stack (for example, the Spack zlib-ng prefix). Runtime-library
discovery searches that prefix and its ``lib`` / ``lib64`` directories for
``libz``. A nonempty ``ZLIB_DIR`` overrides the cached ``MORIS_LIB_Z`` on each
configuration; an invalid prefix is an error rather than a fallback to system
zlib. With the variable unset, the existing cache and normal search are retained.

Runtime requirements are carried by the exported ``moris_runtime`` target and
linked explicitly by MORIS libraries. Unrelated targets no longer inherit them
through directory-wide linking. ``OPENSSL_DIR`` selects SSL and crypto from a
single prefix; ``DL_DIR``, ``RT_DIR``, and ``INTEL_RUNTIME_DIR`` provide optional
overrides for the loader, realtime, and Intel runtimes. Explicit prefixes refresh cached library
locations in both compiler branches. The canonical crypto cache entry is
``MORIS_LIB_Crypto``; the old mixed-case spelling is migrated automatically.
Fortran discovery preserves explicit overrides and otherwise asks the active
compiler for its runtime before searching system locations.

``MORIS_USE_GPERFTOOLS`` controls profiling throughout the build and installed
packages. The old ``USE_GPERFTOOLS`` option initializes it only when the canonical
option is absent. The ``moris::gperftools`` target propagates headers, allocation
compiler flags, and the combined ``tcmalloc_and_profiler`` library. Its finder
and wrapper are installed so downstream consumers can rediscover the dependency.

``MORIS_HAVE_GEOMPACK=ON`` enables XTK's Delaunay subdivision support (default
``OFF``). Set ``GEOPK_DIR`` or ``GEOPK_PATH`` in the environment to the Geompack
installation prefix or library directory, or set ``GEOPK_LIBRARIES`` directly.
The Spack package ``geompack`` (``share/spack/geompack_package.py``) provides the
library; ``make_moris_resource.sh`` then sets ``GEOPK_DIR``, and the variant
``moris+geompack`` enables this option.
Discovery accepts ``geompack3.gcc``, ``geompack3``, and ``geompack`` library names.
The ``moris::geompack`` target carries ``MORIS_HAVE_GEOMPACK`` and its library/runtime
requirements to XTK and installed consumers. Enabling support requires the library;
its finder and wrapper are installed for downstream dependency discovery.

Unit tests always retain one-process coverage when
``MORIS_HAVE_PARALLEL_TESTS=OFF``. Enabling it restores each module's established
process counts, including HMR's 12-process case. Tests declare their processor
requirements to CTest. This applies to unit tests; application examples retain
their existing registration policy.

Eigen products use the selected BLAS library by default, matching Armadillo's
use of optimized kernels even in an unoptimized Debug build. Set
``MORIS_USE_EIGEN_BLAS=OFF`` to use Eigen's native product kernels throughout.
With BLAS enabled, Debug builds also route small dynamic matrix products through
BLAS; optimized configurations retain Eigen's default small-product threshold.
This preserves all runtime checks and the requested compiler optimization flags.
``MORIS_HAVE_SYMBOLIC_STRONG=ON`` selects fully unoptimized symbolic compilation;
ordinary symbolic builds use ``-Og``.

All MORIS Eigen targets publish a common 32-byte dynamic and static alignment
contract. This must also reach input plugins and external consumers: dependency
CPU flags can otherwise mix SSE and AVX allocation and aligned-store assumptions
inside one process.

The dense Eigen LINALG backend uses Eigen's built-in factorizations and does
not require SuiteSparse. Selecting ``MORIS_USE_EIGEN=ON`` with
``MORIS_USE_ARMA=OFF`` therefore does not trigger SuiteSparse discovery.
Sparse solver dependencies remain the responsibility of their solver packages.

The BDDC elasticity and pressure-vessel examples register each eligible Catch
case and MPI process count as a separate CTest entry. Each case runs in its
own MPI process and output directory, with a 600-second timeout and its actual
MPI process count reserved. CTest reports timings and failures individually.
Use ``ctest -R '^EXA-structure-linear-bddc-'`` for BDDC elasticity examples or
``ctest -R '^Thick_Pressure_Vessel-'`` for the vessel cases.
``ctest -V`` shows successful test output.

Formatting and file layout
--------------------------

The repository's ``.cmake-format.py`` defines four-space indentation, lowercase
commands, and a 100-column layout. Use cmake-format 0.6.13 for reproducible
formatting, including package templates::

    cmake-format -i projects/COM/CMakeLists.txt projects/COM/src/CMakeLists.txt
    cmake-format --check share/cmake/morisComponentConfig.cmake.in

Keep module entry points in source, tests, then tutorials order. Within library
files, group headers and sources, dependencies, target setup, package
configuration, and installation. Test and example files should group inputs,
dependencies, targets, then test registration. Preserve ordering where CMake
scope or dependency initialization requires it.

Use short section comments and explain non-obvious requirements beside the
relevant command. New repository-owned files use the copyright and MIT license
header from neighboring files; retain third-party copyright and license notices.
Formatting must not reorder source lists, dependencies, or commands.

Validation
----------

The focused tests require Python 3, CMake, and a C++17 compiler. They do not
require the MORIS TPL stack::

    python3 share/cmake/tests/test_build_configuration.py
    python3 share/cmake/tests/test_shared_library.py
    python3 share/cmake/tests/test_external_input.py
    python3 share/cmake/tests/test_module_selection.py
    python3 share/cmake/tests/test_package_configuration.py
    python3 share/cmake/tests/test_runtime_configuration.py
    python3 share/cmake/tests/test_test_registration.py
    python3 share/cmake/tests/test_example_isolation.py
    python3 share/cmake/tests/test_linalg_coverage.py
    python3 share/cmake/tests/test_linalg_dependencies.py

The first test also accepts a CMake executable as its positional argument.
It exercises user flags, Debug/Release and symbolic modes, PIC, IPO, plugin
includes, and Ninja Multi-Config when Ninja is available. The shared-library
test checks cyclic component dependencies, runtime linking, relocated exports,
and the static build path.
The external-input test checks problem-local plugin builds in static/shared and
multi-config modes, paths with spaces, wrapper arguments, and compiler-error
propagation without modifying the source-tree placeholder.
The module-selection test covers ALL/NONE, exclusions, cache transitions, and
the examples alias. The package-configuration test builds and runs relocated
static/shared consumers with OpenMP off and on, including cyclic dependencies,
repeated lookups, and missing required/optional components. Its OpenMP cases
require a compiler with OpenMP support.
It checks public configuration propagation through standalone components,
header-only targets, namespaced component targets, and ``moris::all_libs``.
It also checks profiling requirements using a small stand-in library by default;
set ``MORIS_TEST_GPERFTOOLS_PREFIX`` to an installed gperftools prefix to exercise
the real profiler. The runtime test covers explicit prefixes, cache changes,
Intel/non-Intel discovery, and absence of directory-wide link requirements.
The registration test covers serial/MPI transitions and CTest processor counts.
The MPI wrapper regression additionally needs an installed MPI C/C++ development
package. It compiles and links real CXX-only and C/CXX clients, with both new
and previously imported MPI targets::

    python3 share/cmake/tests/test_mpi_configuration.py

The example-isolation test checks that every EXA input target uses the shared
path configuration. It also checks that listing EXA cases preserves existing
files, cleanup removes only named per-rank Exodus/HDF5 outputs, and isolated
single/multi-config runs load both input libraries and their callbacks through
target paths. Its multi-config fixture requires Ninja.

Every EXA driver that loads input libraries uses
``moris_configure_example_inputs(driver input_targets...)``. The helper adds
build dependencies and defines ``MORIS_EXAMPLE_INPUT_<target>`` as the actual
target-file path for the driver. Each input receives
``MORIS_EXAMPLE_INPUT_LIBRARY`` for optimization callbacks that reload that
same library. Input sources retain a guarded relative-filename fallback for
standalone builds. These are compile-time paths, independent of the working
directory and aware of Debug/Release subdirectories and platform suffixes.
The helper preserves existing working directories and dependent data sequences.

EXA directories with potentially colliding outputs can call
``moris_isolate_example_tests(driver input_targets...)`` after registering
their tests. The helper assigns one working directory per CTest name and build
configuration and calls the same input-path helper. Test drivers explicitly
remove the outputs used by their checks with ``moris::exa::remove_test_outputs``
immediately before the workflow. Keep dependent create/restart stages together
and preserve their intermediate files; the shared EXA main never cleans the
working directory.

The Eigen alignment regression additionally requires Eigen headers and an AVX2
Linux host. It links baseline-SSE and AVX objects to exercise allocation, copying,
inversion, and deallocation across different SIMD compilation settings::

    python3 share/cmake/tests/test_eigen_alignment.py /path/to/include/eigen3


``.github/workflows/cmake-regression.yml`` runs the framework regression tests and
``python3 share/cmake/tests/check_format.py`` on a runner without the MORIS TPL
stack. The integration workflows explicitly build debug/shared and
optimized/static configurations on the configured self-hosted runners.

With the MORIS dependencies available, a reduced integration build can be run
without the expensive application examples::

    cmake -S . -B build-check -DMORIS_USE_EXAMPLES=OFF -DBUILD_CNT=ON -DBUILD_COM=ON
    cmake --build build-check --parallel
    ctest --test-dir build-check -R '^(CNT|COM)-test-1-procs$' --output-on-failure

Repeat with ``-DMORIS_HAVE_SHARED=ON`` to exercise the shared installation.

External input libraries
------------------------

When the mains targets are enabled, configuration exports ``input_build/<config>/MorisInputConfig.cmake``
and ``input_build/MorisInputTargets.cmake`` in the selected MORIS build directory.
Each configuration also exports ``MorisExecutable.txt`` with the actual MORIS
executable path, including configuration subdirectories or custom output paths.
``share/cmake/input`` consumes these settings to compile an absolute input-source
path in an independent build directory. ``create_shared_object.sh`` selects this
configuration and keeps object files and the compiled library under the problem's
``.moris-input-build`` directory, separately for each selected MORIS build and
configuration. After every successful build, including an up-to-date build, the
wrapper copies the selected library to a temporary file beside the original source
and atomically renames it to the problem's ``.so``. Switching back to an existing
cache therefore restores its library. Problems in separate directories can use
the same input filename and build debug or optimized libraries concurrently.
Failed builds leave the previously published library untouched and do not launch it.
``moris.sh`` and the compile-only wrappers use the shared shell functions in
``share/scripts/moris_input_build.sh`` to invoke CMake directly. They require no
Python helper or ``cmake -P`` script. Cache identities remain compatible with
those created by the former Python helper.
The run wrapper uses the same configuration selection as the input build and
reads the exported executable path. Older builds retain the standard executable
path fallback.

Reconfigure existing MORIS builds once to create the exported settings. External
input builds then read those settings without modifying the MORIS source or build
tree. They do not compile ``projects/mains/input_file.cpp`` or use its shared output,
backup, or lock. The legacy ``shared_object_file`` target remains available for
compatibility; the scripts no longer invoke it.
