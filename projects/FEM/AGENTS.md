# FEM

Make fixture ownership explicit and release objects owned by the test. A FEM `Set` normally deletes its field-interpolator managers; when a fixture attaches stack managers, clear those pointers before deleting the set. Detach other borrowed pointers before their owners go out of scope, and respect setter preconditions: some setters configure behavior through the supplied object and cannot accept `nullptr`.

For measure derivatives, PDV routing, or spatial lumping, also read
`projects/MTK/doc/geometry_sensitivity_checks.md` (repository-relative).
