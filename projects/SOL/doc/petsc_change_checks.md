# PETSc assembly and BDDC change checklist

Read for PETSc matrix/vector assembly, constraints, or BDDC changes in any module.
All paths are repository-relative.

## Configuration source

`projects/SOL/DLA/doc/DLA_BDDC.dox` is the source for AIJ/MATIS selection, managed
preconditioner settings, stiffness/deluxe scaling, nonsymmetric sub-Schur
assumptions, PETSc 3.23.2 workarounds, and serial/parallel factor-package choices.
Consult those sections before changing their implementation; keep recipes there.

## Assembly contracts

- Distinguish MORIS DOF IDs, PETSc global IDs, and MATIS local indices. Element
  values use column-major storage. Assemble each physical element and ghost pair
  once, including ghost stabilization in MATIS.
- Map multivector constraint flags consistently for additive and replacement
  assembly. Propagate constraints to all contributing ranks, including ranks with
  no local constraints. Local row storage retains every RHS column; dense native
  column ownership must sum to the global RHS count.
- Keep unused-ghost compaction collective and preserve row and column support for
  nonsymmetric matrices. Retain the original matrix/map for reassembly. Strong
  constraints require unit rows/columns and zero Newton-correction RHS entries.
- Determine symmetry from the full coupled operator. The thermoelastic vessel
  requires FGMRES and nonsymmetric BDDC; separate physical-field constraints and
  disconnected-subdomain detection matter. Do not apply nodal box-corner metadata
  indiscriminately to enriched cut meshes.
- Regressions should cover sparse/reordered IDs, off-rank constraints, empty
  contributing ranks, repeated assembly, multiple RHS columns, and unused ghosts.
  PETSc-owning Catch cases run separately because PETSc cannot reinitialize after
  finalization.

## Focused validation

Inspect current CTest registration and select affected cases. Existing dedicated
PETSc regression, adjoint-carry, and BDDC configurations can be selected with:

```bash
ctest --test-dir build_dbg -R '^DLA-(PETSc-(Regression|Adjoint)|BDDC)-test-(1|2|4)-procs$' --output-on-failure --no-label-summary
```

Use applicable pressure-vessel cases for physical validation. Their references
and tolerances stay common across equivalent solver variants. Parallel vessel
BDDC requires PETSc's `PETSC_HAVE_MUMPS`; `MORIS_USE_MUMPS` alone is insufficient.
An empty serial coarse problem must retain appropriate native factor defaults.

The checked-in thick-pressure-vessel inputs have one active material with Young's
modulus and conductivity equal to one. Multiple GEN phases do not establish a
material contrast. Inspect active FEM sets and report the contrasts and process
counts actually verified, distinguishing user inputs from these regression cases.
