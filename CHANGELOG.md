# Changelog

## 4.0.0rc1 · Release candidate

- Select phase-specific site pairs, link local distances or widths, test mutual exclusions and a fixed-composition first-shell chemical order model.
- Rotate the uniaxial size and strain model, compare average and local predictions and inspect coordination and angle tables.
- Choose structural CIF blocks, edit ASE supercells and defects and refine explicit periodic atom boxes against reduced PDF data.
- Expose the same inputs through joint catalog, joint run, the box command and the ASE Python interface. Preserve 3.5 projects.

## 3.5.0rc1 · Release candidate

- Added simultaneous Bragg and PDF fitting, shared crystal constraints, profiled nonnegative scales, background, reflection output, separate holdouts and reproducible joint histories.
- Added directional size and RMS strain, a modulus-based stress scale, PDF broadening and motion terms, a registry envelope and an optional local P2 neutron model.
- Added a paired Ni control, desktop workflow, command protocol, schema, numerical and UI checks, revised manuals and release verification. Read 3.4 single-data projects and keep earlier PDF records distinct.

## 3.4.0rc1

- Added Ctrl+R for symmetry-aware lattice, site, occupancy, Uiso and multiphase editing. The original single-phase workflow remains available.
- Added phased refinement, bounded affine links, independent phase profiles, robust loss, r holdouts, full Jacobian diagnostics and a variance parameterization for independently fitted broadening and damping.
- Connected the manual fit to ATG derivative controls, bounded coordinate slice sampling for the local posterior, and parameter sensitivity analysis. Independent damping uses a squared local coordinate with the prior in physical units. Added a synthetic Ni + Fe recovery case.
- Added a JSON command interface for reproducible agent-directed refinement, continuation and desktop review. Updated the illustrated manuals, examples and GUI checks.

## 3.3.0rc1 · Release candidate

### Analysis

- Report bulk and tail effective sample sizes, posterior means, standard deviations, mean ESS, Monte Carlo standard errors and per-parameter flags alongside rank and folded split R-hat.
- Evaluate 16 injected gaps and two null models with simultaneous one-sided binomial bounds. The default for new Mn–O runs is 300 trials per level. The fixed regression controls retain 150 trials.
- Preserve descriptive pointwise Wilson intervals in the output. The stricter threshold can be undefined on data for which an older run produced a number. Re-run saved analyses to apply the new criteria.

### Input and desktop

- Respect labelled Q and F(Q) units independently, prefer explicit NeXus axes and check actual Q sampling before interpolation.
- Add a synthetic P2 neutron structure and curve, an unwindowed Ni F(Q) exercise, a Chinese manual accessible with Ctrl+F1 and a Windows launcher.
- Add environment checks and headless refinement with new output directories and reopenable projects.
- The public reader accepts 3.2 single-phase projects. Earlier saved analyses keep their original fields. Instrument-specific private projects require separate export of individual G(r) curves and structures.

### Reproduction

- Add example and benchmark notebooks, numerical CI, portable synthetic tests, contribution and citation metadata, and local release tooling.

## 3.2 · Local preview

- Introduced standalone public controls, a finite-Q single-phase solver, posterior and ATG inspection, reciprocal-space export and a method guide.
