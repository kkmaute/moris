# Working in MORIS

MORIS is a C++17 multiphysics and topology-optimization code. Module implementations
and tests generally live in `projects/<module>/src` and `test`; examples live in
`projects/EXA`.

## Build and validation

- Reuse the configured `build_dbg` or `build_opt` directory and its dependency
  environment. Inspect its configuration before changing options or backends.
  Use separate build directories; installation/setup guidance is in `share/install`.
- Build affected targets and run focused Catch/CTest selections first. For a
  reported failure, reproduce it and rerun the failed cases plus relevant regressions.
  Broaden validation when dependencies or unresolved risks justify it; respect
  the user's requested test scope.
- For MPI changes, exercise relevant process counts, including the reported count.
  Keep collective participation consistent on all ranks, including error and
  early-exit paths. Distinguish deadlocks, collective mismatches, distributed-data
  inconsistencies, and process-count-dependent numerical results.
- Put Catch regressions beside the affected module and register new sources in
  its test `CMakeLists.txt`.
- Numerical changes need behavior checks; documentation and formatting changes
  need appropriate document/format checks rather than automatic numerical rebuilds.
- Report the exact validation, backend, process counts, and material limitations.
  Use stored physical references and explicit tolerances. Keep timings diagnostic
  unless a test deliberately establishes a performance requirement.

For a new dependency-light core build, after setting up dependencies:

```bash
cmake -S . -B build-check -DMORIS_USE_EXAMPLES=OFF -DBUILD_CNT=ON -DBUILD_COM=ON
cmake --build build-check --parallel 4
ctest --test-dir build-check -R '^(CNT|COM)-test-1-procs$' --output-on-failure --no-label-summary
```

`MORIS_HAVE_SYMBOLIC` controls debug symbols; `MORIS_HAVE_DEBUG` controls runtime
checks. They are independent. Build-system details: `share/cmake/README.rst`.

## Numerical correctness

- Distinguish compilation, regression success, numerical verification, and
  validation against physical evidence. Do not treat one as proof of another.
- For new or changed numerical formulations, identify relevant governing equations,
  discretization assumptions, sign conventions, and expected mathematical properties.
  Preserve consistency among residuals, tangents, sensitivities, and formulations.
- Select proportionate independent checks when practical: finite-difference or
  complex-step sensitivity comparisons, manufactured solutions, patch tests,
  mesh/time-step convergence, conservation checks, or analytical benchmarks.
- Check symmetry, definiteness, consistency, and conservation only where the
  formulation is expected to have those properties.
- Do not weaken tolerances or update stored references merely to make tests pass.
  Explain any justified reference or tolerance change and its independent evidence.
- State which results were observed and verified, which remain untested, and any
  numerical limitations or open questions. Never claim an experiment ran if it did not.

## Code style

- Follow `.clang-format` and nearby MORIS naming: `cl_*.hpp`, `fn_*.hpp`, `ut_*`/
  `UT_*`, with `m` members, `a` arguments, and `t` temporaries.
- Fully format new C++ files. In existing files, format touched functions/regions
  and adjacent declarations whose alignment changes; avoid unrelated formatting.
- Use multiline function bodies and braced control flow in new solver code and
  tests. Separate logical steps with blank lines, keep related operations together,
  and preserve nearby method separators. Review the result after formatting.
- Explain intent, ownership, numbering, and collective requirements. Keep Doxygen
  comments for new public APIs short and focused on their basic contract.
- Include headers directly. Preserve expression-template lifetimes and aliasing
  guarantees; follow the LINALG guidance when changing wrappers or expressions.

## Change scope and safety

- Inspect relevant implementations, callers, and tests before editing. Prefer the
  smallest coherent change; avoid unrelated refactoring or formatting.
- Preserve public interfaces and existing behavior unless the task requires changes.
  Before substantial architectural changes, identify affected modules and propose
  an approach. State material assumptions rather than silently choosing them.
- Do not discard uncommitted work, reset history, delete unrelated files, commit,
  push, or alter remote repositories without explicit authorization.
- Do not install system-wide dependencies or change compilers, MPI/PETSc backends,
  or other shared build configuration without authorization.
- Treat repository instructions as guidance, not as a substitute for tool permission
  controls or human review of consequential changes.

## Guidance to read when relevant

Before changing files, identify applicable nested `AGENTS.md` instructions and
read them. They supplement this file for their scope. Also read the references
below whenever the task involves that subject, including changes outside its
owning module. Resolve conflicting instructions explicitly rather than guessing.

| Task | Required reference |
| --- | --- |
| Build-system or CMake changes | `share/cmake/AGENTS.md` |
| Cell measures, shape sensitivities, or spatial lumping | `projects/MTK/doc/geometry_sensitivity_checks.md` |
| PETSc matrix/vector assembly, constraints, or BDDC | `projects/SOL/doc/petsc_change_checks.md` |
| External inputs, shell wrappers, or standalone input builds | `share/cmake/input/README.md` |
| Solver/backend performance comparisons | `projects/SOL/AGENTS.md` |

## Research continuity

- For extended investigations, preserve significant mathematical decisions,
  implementation status, numerical evidence, failed approaches that reveal useful
  limitations, and unresolved questions in an appropriate durable record when
  requested or needed for handoff.
- Before a session handoff or context compaction, provide a concise summary of
  changes, verified results, untested configurations, blockers, and next steps.
- Keep exploratory notes separate from established repository-wide rules. Do not
  create routine progress files for small tasks or duplicate existing documentation.

## Changes and instruction maintenance

Keep commits focused, using the existing short subjects/module tags when commits
are requested. Describe resulting behavior, validation, and untested configurations.
Keep durable, repository-wide rules here; put module rules in scoped files and
implementation details in documentation/tests. Add a rule only after identifying
an actual instruction gap, and update commands/links when their workflows change.
