# Changelog

## 1.0.0

- Initial public release of Kailong PDF for atomic pair distribution function (PDF) structural refinement.
- Single-phase, multiphase, and symmetry-aware manual refinement (`Ctrl+R`) with bounded affine ties, robust (`soft_l1`) loss, and r-range holdouts.
- General site-pair and local coordination shell refinement (`Ctrl+L`), shared distance/width groups, mutual exclusions, and fixed-composition first-shell chemical short-range order.
- Simultaneous Bragg + PDF joint refinement (`Ctrl+J`) with uniaxial size/strain microstructure, correlated-motion terms, and independent holdouts.
- Multi-block CIF selection, optional ASE supercell/defect editing (`Ctrl+Shift+M`), and explicit periodic atom-box refinement (`Ctrl+B`).
- ATG-certified Jacobian reduction with full-Jacobian polish, analytically marginalized Bayesian UQ with modern multi-chain diagnostics, and simultaneous Bonferroni–Clopper–Pearson blind first-shell splitting tests.
- Reproducible CLI (`kailong`, `kailong-gui`, `kailong-verify`, `kailong.cmd`) with JSON schemas, Windows and Linux `pip` packaging, and Windows x64 desktop bundle.
