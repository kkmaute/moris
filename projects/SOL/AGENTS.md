# Linear, nonlinear, and time solvers

For backend performance investigations, compare identical problem configurations, compiler optimization settings, numerical tolerances, and MPI process counts. Control and report math-library thread counts and MPI CPU binding. Repeat measurements and alternate backend order before drawing conclusions about timing differences. Keep timing thresholds out of numerical regression tests unless explicitly justified as regression requirements.

Make solver/vector ownership and failure propagation explicit. Preserve deliberate
single-update and multi-algorithm workflows when changing convergence handling.
Changes to communication or ownership need MPI regressions at relevant counts.

For PETSc matrix/vector assembly, constraints, MATIS, or BDDC, read
`projects/SOL/doc/petsc_change_checks.md` and
`projects/SOL/DLA/doc/DLA_BDDC.dox` (repository-relative). Use the former for
review/test invariants and the latter for configuration and version-specific details.
