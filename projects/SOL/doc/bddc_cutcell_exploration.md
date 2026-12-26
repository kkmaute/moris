# BDDC for immersed and cut-cell problems: exploration plan

Recorded: 2026-12-24.

Status: research findings and proposed future work. No solver changes or new
numerical experiments were performed for this investigation. Repository and
dependency observations below describe the configuration inspected on that date;
recheck them before implementation.

## Recommendation

Retain PETSc BDDC and investigate cut-cell stabilization, coarse constraints for
fragmented subdomains, physical near-nullspace modes, and multilevel scalability.
Adding BDDCML as another backend is not the first priority: switching libraries
alone would not establish robustness or performance comparable to the literature.

Start with controlled 3D scalar-diffusion and symmetric-elasticity benchmarks.
Use their results to decide whether topology metadata, physical modes, or
stabilization improvements should receive the first substantial implementation.
Keep the current nonsymmetric thermoelastic solver configuration as a separate
application and regression baseline.

## Target paper and interpretation

Febrianto et al., *A three-grid high-order immersed finite element method for the
analysis of CAD models*, Computer-Aided Design 173 (2024), 103730:
[DOI](https://doi.org/10.1016/j.cad.2024.103730),
[open manuscript](https://arxiv.org/html/2401.07823v2).

The approach combines basis extrapolation for small-support coefficients with
BDDC corner constraints, edge/face averages, arithmetic interface weighting, and
connected-component treatment of fragmented subdomains. Large parallel studies
use three-level BDDC. The reported numerical studies concern 3D scalar Poisson
problems, including linear and quadratic approximation; they do not establish
equivalent performance for enriched thermoelasticity, contact, or nonlinear
structural problems. The three geometry/discretization grids and three BDDC
levels are separate hierarchies.

The stabilization expresses original coefficients as `u = E * u_reduced` and
solves `A_reduced = transpose(E) * A * E` with
`f_reduced = transpose(E) * f`. It avoids simply discarding basis functions.
The paper uses a physical basis-support fraction threshold of 1/8; this is not
an integration-cell volume threshold or an automatically suitable MORIS default.

## Current MORIS capabilities and gaps

| Capability | Observation | Exploration needed |
| --- | --- | --- |
| Distributed subdomain matrices | Implemented through MATIS | Preserve existing assembly contracts |
| Corner, edge, and face constraints | Exposed; face constraints disabled in MORIS parameter defaults | Compare appropriate combinations on controlled cuts |
| Disconnected-subdomain detection | PETSc option exposed | Validate detected components against enriched connectivity |
| Explicit geometric corners | Current selection assumes Cartesian nodal subdomains | Do not apply indiscriminately to enriched cut meshes |
| Stiffness and deluxe scaling | Both exposed | Compare robustness, setup cost, and memory |
| Physical near-nullspace modes | Existing modes preserved through compaction; no construction of elasticity rigid-body modes found | Construct modes in the actual approximation space |
| Multilevel BDDC | Available in installed PETSc; no named MORIS level/coarsening controls | Expose managed settings and benchmark |
| Basis extension/agglomeration | XTK implementation includes parallel communication | Verify its stabilization properties before adding another implementation |

Relevant implementation entry points, relative to the repository root:

- `projects/SOL/DLA/src/cl_DLA_Preconditioner_PETSc.cpp`
- `projects/FEM/MSI/src/cl_MSI_Solver_Interface.cpp`
- `projects/XTK/src/cl_XTK_Basis_Processor.cpp`
- Parameter defaults in `projects/PRM/src/fn_PRM_SOL_Parameters.hpp` and
  `projects/PRM/src/fn_PRM_XTK_Parameters.hpp`.

The inspected `build_opt` selects PETSc 3.23.2 with MUMPS and ParMETIS enabled.
Its public headers include multilevel and local-adjacency BDDC interfaces.
Native expert options already allow exploratory settings beyond named MORIS
parameters. Missing managed parameters do not imply missing PETSc capability.

## Proposed investigation and implementation sequence

### 1. Validate disconnected components and coarse constraints

Build cases with several disconnected physical pieces on one MPI rank. Check
that every floating component has enough independent coarse constraints to
control its scalar constant mode or elasticity rigid-body modes. Compare
PETSc-detected components and constraints against known geometry/connectivity.

Use the existing disconnected-detection option first. If it does not represent
the discretization adequately, supply explicit local adjacency through the
solver interface using field, enrichment, and connectivity information. Avoid
heuristics based only on coordinates or shared-node counts. Account for actual
operator couplings, including stabilization and interface contributions.

Any supplied graph must use MATIS local ordering and be remapped after unused-DOF
compaction. Keep MORIS IDs, PETSc global IDs, and local indices distinct. Preserve
collective participation, constraints, and the original matrix for reassembly.

### 2. Construct physical near-nullspace information

Represent scalar constants and elasticity translations/rotations in the active
approximation space. For 3D elasticity, include three translations and three
rotations as appropriate. Coordinate formulas applied directly to coefficient
entries are not generally sufficient for enriched or noninterpolatory bases.

Use PETSc's near-nullspace-based constraint machinery before introducing custom
coarse-basis construction. Distinguish near-nullspace information from an exact
global nullspace: global boundary constraints and floating local subdomains have
different requirements. Revalidate metadata after geometry or DOF-layout changes.

### 3. Expose and assess multilevel BDDC

Add named MORIS settings for additional BDDC levels and the coarsening ratio,
documenting PETSc semantics. Zero additional levels is the default two-level
method; one additional level permits a three-level hierarchy. Inspect the actual
hierarchy produced for each process count.

Keep existing defaults initially. Measure coarse-solve time and memory as the
number of subdomains grows. Additional levels may increase iterations; judge
them by total cost rather than iteration count alone.

### 4. Assess existing XTK basis extension

Evaluate `activate_basis_agglomeration` and its interpolation-matrix updates
against polynomial reproduction, conditioning under progressively smaller cuts,
thin-feature behavior, and off-rank dependencies. Establish how its selection
and extension rules differ from the target paper before claiming equivalence.

Compare with the current ghost-stabilized formulation on the same physical
problem. If basis reduction is adopted, verify output reconstruction, boundary
constraints, adjoints, geometry sensitivities, and geometry-change invalidation.

### 5. Investigate adaptive coarse constraints on SPD problems

After the fixed-constraint baseline, evaluate adaptive constraints on scalar
diffusion and symmetric elasticity. Account for local eigenproblem setup,
additional coarse unknowns, and memory. Confirm requirements in the installed
PETSc version before exposing managed parameters.

Retain FGMRES and nonsymmetric BDDC settings for the coupled thermoelastic vessel.
Do not transfer SPD adaptive-constraint assumptions to its full coupled operator.

## Benchmark and acceptance criteria

Use controlled 3D diffusion and elasticity cases with linear/quadratic
approximation, tiny cuts, disconnected pieces within one rank, and thin
connections. Include MPI layouts that exercise unused ghosts and ranks with no
local contributions. Preserve existing AIJ/MATIS and adjoint regressions.

Start with existing settings, then vary disconnected detection, face constraints,
scaling, and levels separately. Compare both strong and weak scaling at process
counts supported by the available machine. Hold mesh, loads, material properties,
stabilization, tolerances, thread counts, and CPU binding fixed within each solver
comparison; repeat measurements and alternate comparison order.

Record:

- Explicit residuals and physical fields/IQIs against direct-solver references.
- Iterations for every linear solve and totals across nonlinear corrections.
- Setup, solve, and total workflow time, including local/coarse factorization
  costs where separable.
- Component counts, coarse-space size, and actual hierarchy structure.
- Maximum resident memory per rank and aggregate rank memory, identifying the
  measurement method and avoiding double-counted shared memory where possible.

Numerical correctness is required for every variant. Timing and iteration counts
remain diagnostics rather than regression thresholds. A more elaborate method
should demonstrate robustness or total-cost benefits that justify its setup and
memory overhead. No speedup or scalability claim is established by this note.

## Related literature and relevance

1. **Badia and Verdugo (2018), Robust and scalable domain decomposition solvers
   for unfitted finite element methods.** Older but particularly relevant:
   stiffness weighting and improved coarse DOFs address poor behavior of
   straightforward BDDC on unfitted systems.
   [Open manuscript](https://arxiv.org/abs/1703.06323),
   [DOI](https://doi.org/10.1016/j.cam.2017.09.034).

2. **Bonilla Moreno, Guarino, and Antolin (2026 preprint), A ROM-based BDDC solver
   for unfitted p-FEM level-set-based two-dimensional lattice structures.**
   Directly relevant high-order unfitted BDDC work, with one lattice cell per
   subdomain and reduced-order acceleration of cut-element assembly. Its
   specialized 2D construction is not a ready replacement for general 3D enriched
   multiphysics. The journal reference is assigned to a 2027 volume despite the
   2026 preprint and DOI.
   [Open manuscript](https://arxiv.org/abs/2604.09113),
   [DOI](https://doi.org/10.1016/j.cma.2026.119304).

3. **Badia, Droniou, Manyer, and Tushar (2026), Analysis of BDDC Preconditioners
   for Nonconforming Polytopal Hybrid Discretization Methods.** Relevant analysis
   for irregular polytopal meshes and HDG/HHO-type skeletal discretizations;
   guarantees do not transfer directly to MORIS's continuous enriched formulation.
   [DOI](https://doi.org/10.1137/25M1768801).

4. **Badia and Manyer (October 2026 preprint), Geometric multigrid preconditioners
   for unfitted discretisations of the de Rham complex.** An alternative direction,
   not BDDC: aggregation-aware patches and multilevel/auxiliary-space techniques
   provide a useful comparison for longer-term solver architecture.
   [Open manuscript](https://arxiv.org/abs/2610.22865).

PETSc references: [BDDC overview](https://petsc.org/release/manualpages/PC/PCBDDC/),
[levels](https://petsc.org/release/manualpages/PC/PCBDDCSetLevels/), and
[local adjacency](https://petsc.org/release/manualpages/PC/PCBDDCSetLocalAdjacencyGraph/).
These release-documentation links can describe a newer version than the installed
one; verify APIs, options, and restrictions against the actual dependency.

For MORIS configuration and assembly contracts, consult
[DLA BDDC documentation](../DLA/doc/DLA_BDDC.dox) and the
[PETSc change checklist](petsc_change_checks.md).
