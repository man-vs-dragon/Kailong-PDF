# Testing Kailong PDF

Run all commands from the repository root. Use the bundled synthetic controls when comparing builds. Keep the initial structure, data grid, Q window, r range, parameter bounds and weights fixed across the comparison.

## Portable numerical checks

The [workflow](../.github/workflows/numerics.yml) targets CPython 3.13 on Windows and Ubuntu. It compiles the source and exercises four test modules with the [CI dependencies](../requirements-ci.txt). This suite runs without the desktop, GSAS-II or ASE.

In an activated, isolated CPython 3.13 environment, install the test dependencies once. Avoid changing the GSAS-II environment for this step.

```text
python -m pip install --only-binary=:all: -r requirements-ci.txt
```

Run these commands individually. For timing comparisons, set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to `1` before starting Python.

```text
python -B -X utf8 -m unittest discover -s tests -p test_release.py -v
python -B -X utf8 -m unittest discover -s tests -p test_import_scattering.py -v
python -B -X utf8 -m unittest discover -s tests -p test_split.py -v
python -B -X utf8 -m unittest discover -s tests -p test_diagnostics.py -v
```

| Test module | Regression checks |
| --- | --- |
| [Release](../tests/test_release.py) | Manifest entries, version agreement, documentation links, ZIP layout and checksums |
| [Scattering input](../tests/test_import_scattering.py) | Axis and signal units, file labels, NeXus data selection, detector geometry, TOF calibration and equivalent S(Q) and F(Q) transforms |
| [First shell](../tests/test_split.py) | Null and split synthetic controls, model probabilities, domain checks and permutation consistency |
| [Sampling](../tests/test_diagnostics.py) | Rank and folded split diagnostics, chain drift, autocorrelation and effective sample sizes |

Check the test counts and any skipped cases. NeXus cases skip when `h5py` is absent. The CI environment includes it.

## Windows desktop and structure checks

Use the [desktop setup](../README.md). Run the full test suite and the end-to-end verification in PowerShell.

```powershell
.\kailong.cmd --test
.\kailong.cmd --verify
```

The launcher configures the bundled Python library paths and thread counts. Optional ASE checks need an ASE-enabled interpreter. Set `KAILONG_ASE` to its `python.exe` if automatic detection fails. A successful run with skipped tests leaves that integration unverified.

The verification script regenerates the synthetic Ni input, fits the bundled example and tests single-shell and split-shell controls. It prints a JSON summary and uses a temporary directory by default. These controls check recovery under specific simulation assumptions. They cannot establish peak resolution for an experimental sample.

For an interactive desktop check or retained verification files, activate the GSAS-II Python environment with its library paths first. Confirm `python` refers to that environment. Choose a new output path for each retained run.

```powershell
python -B -X utf8 tests/ui/ui_smoke.py
python -B -X utf8 tests/ui/manual_ui_check.py
python -B -X utf8 tests/ui/joint_ui_check.py
python -B -X utf8 src/verify_demo.py --out output/ni-check
```

All three UI checks need a Windows desktop session. They cover fit workers, posterior views, rank diagnostics, reciprocal-space display, tables, help, export, site editing, invalid entries, constraints, phase changes, profile additivity, paired history and continuation. Run them with `.\kailong.cmd --ui-test`. The last command writes `summary.json` and associated results to the chosen directory.

For the paired Ni control, check a within 0.0001 Å of 3.55212 Å, PDF Rw below 3% and Bragg Rwp below 4%. Local tests include extinction and intensity checks, profiled nuisance variables, directional derivatives, zero-size-term parity, dual-domain exclusions and [joint commands](joint-api.md).

The complete local suite also checks the manual Jacobian against centered finite differences, parity with the regular P2 forward curve at matching values, recovery of synthetic Ni + Fe, exclusion of altered holdout observations, posterior integrals and [JSON command](manual-api.md) round trips.

The 4.0 control also checks the first Ni shell (12 neighbours at about 2.512 Å), and a seeded 216-atom Ar box with 2,500 trial moves. Check [synthetic-reference.json](synthetic-reference.json) for the recorded build. The local suite exercises CIF block selection, symmetry, derivative projections, shared shell parameters, chemical order, box increments against full recalculation and project replay. The Windows UI checks exercise the six desktop workflows, including the optional ASE process when configured.

## Reporting a regression

Include the version or commit, interpreter and library versions, command, failing assertion, expected tolerance and observed value. For stochastic results, include the seed and number of draws or simulations. See the [contribution guide](../CONTRIBUTING.md) for sharing examples.
