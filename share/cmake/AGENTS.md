# CMake changes

Use lowercase commands and the repository's `.cmake-format.py` with `cmakelang`
0.6.13. Explain non-obvious dependency or compatibility decisions. Build-system
organization and option contracts are in `share/cmake/README.rst`.

Run these dependency-light checks for build-system changes from the repository root:

```bash
python3 share/cmake/tests/test_build_configuration.py
python3 share/cmake/tests/test_shared_library.py
python3 share/cmake/tests/test_test_registration.py
python3 share/cmake/tests/check_format.py
```

For standalone input builds, also read `share/cmake/input/README.md`.
