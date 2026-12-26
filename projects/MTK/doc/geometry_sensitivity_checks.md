# Geometry sensitivities and lumped operators

Read for cell measures, geometry sensitivity assembly, or spatial lumping in any module.

Invalidate cached cell-shape classifications whenever coordinates, connectivity, or cell information changes. Coordinate owners must also invalidate the cache when edits bypass cell setters. Use dimensionless direction checks for shape classification so the result is independent of cell size. Validate measure derivatives against finite differences after geometry edits, including curved higher-order cells; a rectangular unperturbed cell does not imply that coordinate perturbations remain rectangular.

Batch requested coordinate derivatives so cluster traversal, interpolation setup, and quadrature work are shared. Skip inactive coordinates and retain the scalar path when only one derivative is requested. Preserve primary/void and leader/follower routing, coincident enriched-vertex correspondence, and repeated or permuted PDV assembly indices. Keep geometry-dependent derivative results local to the evaluation unless a separate cache has an explicit invalidation contract. Regressions should cover request masks, geometry edits, and independence from the scalar derivative cache.

Keep spatially lumped operators compact through both matrix-vector products and matrix/block assembly. Document the field and temporal-basis ordering, including off-diagonal temporal blocks; preserve the formulation's time coupling when lumping spatial entries. Compare both supported operations against explicit dense references, and exercise the Armadillo and Eigen interfaces when changing the shared operator.
