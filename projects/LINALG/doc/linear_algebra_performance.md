# Linear algebra performance

This note records what was measured when small matrix products were sped up, and
the ideas that were postponed. The measurements are from January 2027: Release
build without LTO, one MPI rank, one thread, AMD Ryzen 9 5950X (Zen 3),
Armadillo backend, OpenBLAS 0.3.29. They are CPU times and diagnostic only; no
test depends on them.

## Implemented

| Change | Effect |
| --- | --- |
| Store matrices of up to 16 entries without allocation | with the next change: 284 s to 227 s for the ten examples below, with MKL |
| Loops instead of BLAS for small products, `fn_small_products_Arma.hpp` | see above |
| OpenBLAS before MKL on the link line, `trilinos_new.cmake` | 6% without the loops, 1% with them |
| Limit for products of a column with a row raised from 64 to 1024 multiplications | 227 s to 223 s; part of this may be variation between runs |
| No stress term for the deformation gradient form of `IWG_Isotropic_Struc_Nonlinear_Bulk` | Time-DG 19.9 s to 17.8 s, Toss Ruler 14.5 s to 12.5 s, half rings 14.4 s to 13.5 s and 12.8 s to 11.7 s |

The ten examples are U-bend optimization, turbulent channel, contact
sensitivity, flow around four cylinders, Time-DG cantilever sensitivity,
oscillating flow, elastic half ring (Mlika, Seitz), Toss Ruler, and a 3D
pressure vessel. Runs of the same example vary by up to 10%. Alternate the
variants and repeat them before drawing conclusions.

## Choosing the size limits

The limits in `fn_small_products_Arma.hpp` are based on the products that the
examples really compute: about one billion calls, 646 shapes of which account
for 99.5% of the estimated cost. With the best choice for each shape, only about
1 s of 223 s would be left to gain, and most of that is included in the limit
for products of a column with a row. A uniform grid of shapes is misleading: it
suggested lower limits for 8 to 18 rows, which gain almost nothing in practice.

Repeat the measurement for a new processor or BLAS library. On Zen 4 the limits
have not been measured.

## Postponed ideas

Before the stress term was removed, matrix and matrix-vector products took about
36 s of 223 s. Doing less work promises more than faster products.

### Collect all integration points of an element

`compute_jacobian` adds one product `B^T (C B)` per integration point, for
example 36 x 36 with 4 terms. Stacking `B` and the weighted `C B` of all
integration points gives a single product with many terms, for which BLAS is
much more efficient: a 36 x 36 product takes about 0.7 us with 4 terms, but only
2.4 us with 36 terms.

- Expected gain: about 5% for the Time-DG and Toss Ruler examples, in which the
  remaining 36 x 36 products with 4 terms take about 9% of the time.
- Effort: large. The element loop, not the IWG, would have to own the products.
- Check: identical element matrices, including coupled dof types, ghost and
  interface terms, and staggered assembly.

### Skip the Jacobian in the last Newton pass

The Jacobian of the converged Newton iteration is not used. Evaluating the
residual first and the Jacobian only if the iteration continues would avoid it.

- Expected gain: 3 to 19% at most. Evaluating residual and Jacobian separately
  repeats work that they share, which reduces the gain.
- First step: measure the net gain before changing the solver.
- Check: convergence criteria, load and time stepping, staggered solvers, and
  sensitivity analyses that reuse the last Jacobian.

### Newer memory allocator

Allocation took 4 to 13% of the time before small matrices were stored without
allocation; the remaining share is not known.

- Expected gain: a few percent.
- Limitation: the system tcmalloc 2.5 aborts with Trilinos because it lacks
  aligned `new`. A newer version would be a new dependency.

### Block structure of the transformation matrices

`Equation_Object::get_egn_obj_jacobian*` multiplies the element matrix with the
T-matrix from both sides. The T-matrix couples each dof component only with
itself; 8 to 50% of its entries are nonzero in most products.

- Expected gain: at most 1%; the products take 2.7 s of 223 s.
- Skipping zeros in a loop is not sufficient: it was between 24% faster and 54%
  slower than BLAS. Products of the diagonal blocks would be needed.

## Not covered

Timings on more than one rank, large 3D problems in which the direct solver
dominates, the Eigen backend, and other processors.
