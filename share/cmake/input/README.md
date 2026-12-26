# External input workflow

Read when changing standalone inputs, external-input build scripts, or shell wrappers.
Paths are repository-relative.

The shell wrappers use `share/scripts/moris_input_build.sh` to configure and build the standalone CMake project in `share/cmake/input/`. Keep this workflow free of Python build helpers and source-tree `tmp/input.so` links. Each input has a `.moris-input-build/` cache beside its source, keyed by the selected MORIS build/configuration, and its shared object is produced beside the input source. External inputs must supply their own configuration defaults rather than assume that EXA test-driver globals exist in the normal MORIS executable.

When external-input settings are missing, first verify the `moris.sh` selected by `PATH`, `MORISROOT`, and `MORISBUILDDBG`/`MORISBUILDOPT`. The selected build must contain `input_build/<configuration>/MorisInputConfig.cmake`; reconfigure that existing build to generate the export. Do not accidentally use a different checkout or introduce a placeholder-link fallback.
