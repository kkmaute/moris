# DG-in-time tutorial and slides

This directory explains the implemented energy-corrected DG(1), alpha=4 structural formulation. The tutorial and slides are each readable independently. The tutorial gives the full derivations and implementation map; the slides are suitable for a graduate introductory seminar.

- `Time_DG_Tutorial.tex` / `.pdf`: tutorial.
- `Time_DG_Slides.tex` / `.pdf`: presentation (16:9).
- `make_figures.py`: independent oscillator algebra/refinement checks, quartic-potential energy/work checks, conventional-versus-corrected energy identities, and figure generation.
- `figures/`: included vector PDF figures and generated oscillator data.
- `figures.gnuplot`: generated plotting instructions.
- `verification.txt`: numerical check results.

All necessary figures are included; the sources do not depend on the earlier local `report.pdf`, an external bibliography, or `/tmp` assets. No C++ implementation changes accompany these documents.

## Rebuild

Run from this directory with a normal TeX installation (Beamer and standard AMS/graphics packages):

```bash
latexmk -pdf -outdir=/tmp/moris-dg-docs Time_DG_Tutorial.tex
latexmk -pdf -outdir=/tmp/moris-dg-docs Time_DG_Slides.tex
```

Alternatively, Tectonic resolves references automatically:

```bash
tectonic --outdir /tmp/moris-dg-docs Time_DG_Tutorial.tex
tectonic --outdir /tmp/moris-dg-docs Time_DG_Slides.tex
```

Create the output directory first. Copy the final PDFs back here if desired. Sources should be compiled with this directory as the working directory so relative figure paths resolve.

To regenerate figures and rerun the independent numerical checks:

```bash
python3 make_figures.py
```

This requires only Python's standard library and `gnuplot` with `pdfcairo`, and Ghostscript (`gs`, for PDF compatibility); it does not build or run MORIS. The printed oscillator one-slab identities are checked with exact rational arithmetic. Scalar nonlinear energy/work defects (with and without a prescribed time-varying load) and third-order linear endpoint refinement are checked numerically. These checks are intentionally separate from existing MORIS C++ regression tests, which were inspected but not rerun for the documentation task.

## Provenance and scope

Code snapshot: `cmake-refactor` working tree inspected 2026-12-16, base commit `6418043ad`. The arch example was a pending working-tree addition. Its numerical observations are from the prior archived runs in `/tmp/moris-shallow-arch-20261212`, not new runs for this tutorial; the documents state that distinction. Those archives are not needed to build or understand the documents. All plots here are independent unit-oscillator calculations and do not represent MORIS timings.

The nonlinear energy identity is qualified by its constant-mass, potential, quadrature, and convergence assumptions. No unconditional nonlinear decay, exact angular momentum conservation, contact support, global multiplier DOFs, checkpointing, or changing-mesh history transfer is claimed.

Document build verification: the final 33-page tutorial and 60-slide presentation were compiled with Tectonic, with no warnings or overfull/underfull boxes in the final build logs. Representative equation, figure, input, and implementation pages were rendered and visually reviewed.

Slides 8–10 explicitly count current-slab unknowns, conventional DG test equations, corrected endpoint replacements, and the reduction after velocity elimination. Slides 11–12 derive the jump from integration by parts and causal numerical traces. Slide 13 defines `N0`, `N1`, and the independent test/trial indices `a,b`; slide 14 expands the temporal integral matrix into all four entries, identifies rows and columns, and gives an off-diagonal example. Slides 15–16 derive and combine the Lagrange kinematic rows; slides 17–29 derive both momentum rows, expand the 4-times-first minus 2-times-second combination, illustrate the nonlinear force mismatch, derive its energy defect, and explain the correction and its limits. The tutorial includes the same definitions and derivation. Exact rational row-transformation and affine/nonlinear force checks are included in `make_figures.py`.

The momentum extension includes an exact cubic-force trial-path example and independent conventional/corrected scalar DG solves with a quartic potential. Their energy identities are checked separately, including the uncorrected force-mismatch term. The largest identity defects in the recorded checks are below 6e-16. No MORIS C++ test suite was run for these documentation changes.

Slide 19 explicitly substitutes the linear Lagrange force history into both force moments and collects coefficients to obtain the actual incoming force. Slide 20 defines the temporal linear projection and proves that, for a general nonlinear force history, `4F0-2F1` is always its projected incoming value, which may differ from the actual incoming force. The tutorial includes both derivations.

Slide 21 recalls the displacement/velocity jumps and defines both accepted incoming and current outgoing energies. Slides 22–25 derive the slab identities, kinetic/potential increments, and force-mismatch energy balance step by step. Slide 26 discusses the signs and physical meaning of the jump dissipation and force-mismatch terms. The requested gradient/Laplacian comparison sentence was removed. The tutorial contains the same expanded derivation, with every intermediate algebraic identity checked in the scalar verification script.

All 98 displayed equations in the slides are numbered, with LaTeX labels and cross-references at their main reuse points. Slide 22 explicitly adds the two momentum rows (32) and (33), shows their sum in (47), and rewrites it as integrated momentum in (48). Subsequent energy, correction, and reconstruction steps refer to their source equations. Slide and tutorial equation numbers belong to independent sequences. Final checks found no duplicate labels, unresolved references, or compiler/layout warnings.
