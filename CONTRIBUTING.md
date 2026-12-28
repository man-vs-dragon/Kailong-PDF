# Contributing to Kailong PDF

Reports and contributions in English or Chinese are welcome. See the [code of conduct](CODE_OF_CONDUCT.md) and [security reporting guidance](SECURITY.md).

## Reproduce the observation

Choose the application bug, unexpected scientific result or feature request form. Include the smallest shareable example. The bundled Ni example and the generators in [src/examples_synthetic.py](src/examples_synthetic.py) are good starting points. Saved projects can contain spectra, structures and fitted results. Check every attachment before sharing it.

For a numerical discrepancy, specify the data quantity and units, preprocessing, probe, fit grid, model, constraints and uncertainty assumptions. When comparing Rw, also report how residuals were normalized and weighted. An independent reference or a recovery test with known input is especially useful.

## Prepare a change

1. Start from `main` and keep each change focused. Preserve UTF-8 paths and explicit physical units.
2. Add a regression test for changed behavior. For numerical work, explain the tolerance, cite the method and include a control that would expose failure. Use a fixed seed for randomized tests.
3. Follow the [testing guide](docs/testing.md). Run the portable checks for numerical changes. For changes to refinement or the desktop, run the relevant Windows checks where available.
4. Update the affected documentation. Describe the result, the commands you ran and any untested paths in the pull request. Include only files you have permission to share.
