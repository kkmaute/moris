# LINALG

Preserve native Armadillo and Eigen expression templates where safe. Evaluate explicitly when operand lifetime or aliasing requires it, and explain non-obvious ownership decisions. When changing matrix wrappers or expression helpers, test deferred evaluation, overlapping assignments, and expressions returned from functions, including the lifetime of their operands.

For compact spatially lumped operators, also read
`projects/MTK/doc/geometry_sensitivity_checks.md` (repository-relative).
