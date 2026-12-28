# Kailong PDF · 4.0.0rc1

[中文](README.md) · [Chinese quick start](docs/quickstart.zh-CN.md) · [Illustrated manual (中文)](docs/Kailong-Manual-zh-CN.pdf) · [Methods (中文)](docs/Kailong-PDF.pdf) · [Release notes](RELEASE_NOTES.md) · [Cite Kailong](CITATION.cff)

Kailong PDF fits structural models to **atomic pair distribution functions**, G(r). Start with a crystal structure, select a shell of neighbours and test whether its local distance or width explains a feature in your data. A matching powder diffraction pattern can constrain the average structure in the same fit.

**Windows x64 · Chinese desktop interface · PowerShell and JSON workflows · Synthetic examples included**

## Download and start

Choose an archive from **Releases** and extract the entire folder.

| Archive | Choose it for | Launch with |
| --- | --- | --- |
| `Kailong-PDF-4.0.0rc1-windows-x64.zip` | Desktop use and scripting | `Kailong.exe` |
| `Kailong-PDF-4.0.0rc1-source.zip` | Reading or developing the code and running from source | `kailong.cmd` |

Both archives require a working Windows [GSAS-II](https://github.com/AdvancedPhotonSource/GSAS-II) **App** installation. It supplies Python, wxPython and the crystallography modules. Check the [tested versions](requirements.txt). [ASE](https://ase-lib.org/) is optional for supercell and defect editing.

Open PowerShell in the folder containing `kailong.cmd` and check the environment.

```powershell
.\kailong.cmd --doctor
```

If detection fails, set `$env:KAILONG_GSAS = 'C:\GSAS-II\App'` using your own App folder containing `python.exe`, `pythonw.exe` and the `GSAS-II` directory. For ASE, point `$env:KAILONG_ASE` to its Python **executable**. Repeat the check, then run `.\kailong.cmd` in that same session.

## Your first fit

1. Launch without a project to load synthetic X-ray Ni. Press **F5** for the initial curve. The [starting CIF](example/synthetic_Ni.cif) has a cubic lattice parameter of 3.510 Å.
2. Press **F9**. Compare the curves and inspect their difference. The [reference run](docs/synthetic-reference.json) recovered **a ≈ 3.55211 Å** and **Rw ≈ 2.312%**. The simulated value was 3.55212 Å. Experimental residuals depend on the data and model.
3. Press **Ctrl+S** to save a `.klproj` with its history. **Ctrl+E** exports the current curve as CSV. **F1** opens the guide and **Ctrl+F1** opens the manual.

![Synthetic Ni fit with the observed, calculated and difference curves](docs/desktop.png)

## Try a local shell with Bragg data

Select **数据 → 添加 Ni 联合模拟谱** to load the paired Ni example. Press **Ctrl+J**, then **F9** to establish the average-structure baseline.

Press **Ctrl+L**. Select the shortest Ni1–Ni1 shell and click **加入所选壳** (add selection), then **应用到联合模型** (apply). Press **F9** in the joint window. Open **Ctrl+Shift+J → 局部配位** to inspect the shell. The synthetic reference gives 12 neighbours near 2.512 Å.

![Joint refinement showing synthetic PDF and Bragg residuals](docs/joint-results.png)

Local centres and widths affect the PDF. Bragg intensities and reported bond angles use the average geometry. Compare both residuals, check parameter bounds and hold out an interval before adding more variables. Shared measurements can give correlated residuals.

## Bring your own data

Press **Ctrl+N**, then **Ctrl+I**. Select the probe, signal, units and a three-dimensional periodic CIF. Choose the appropriate structure block if prompted.

- For **G(r)**, match the original Q limits and window. Unwindowed **S(Q)** or **F(Q)** can be transformed again. Raw counts and detector images require experimental corrections. Electron scattering uses a kinematic approximation.
- For **joint refinement**, pair the PDF with one same-probe powder profile from the same sample. Use corrected d or Q intensities or a calibrated fixed-angle neutron TOF profile. The model uses symmetric pseudo-Voigt peaks.
- For **magnetic or modulated structures**, supply a 3D nuclear model with valid coordinates, symmetry and supported scattering factors.

| Task | Shortcut | What to check |
| --- | --- | --- |
| Edit sites, occupancies, bounds or multiple phases | **Ctrl+R** | Start with the Ni + Fe example. Phase scales are signal coefficients. |
| Select site pairs and link distances or widths | **Ctrl+L** | Check the phase, labels and shell interval in the [joint model](docs/joint-api.md). |
| Model vacancies, substitutions and displacements | **Ctrl+Shift+M** | Check composition after [ASE editing](docs/ase40.md). |
| Fit a periodic atom box | **Ctrl+B** | Try synthetic Ar. Inspect [candidate structures](docs/box40.md) with **Ctrl+Shift+B** and compare seeds. |
| Inspect uncertainty or compare data sets | **F4** | Review [sampling diagnostics](docs/diagnostics.md) and held-out errors. |
| Examine early Jacobian approximations | **Shift+F4** | Check the final full-derivative calculation. |
| Compare P2 neutron models | **Shift+F9** | Mn–O and Mg–O have different assignments. Test [Mn–O splitting](docs/split-validation.md) separately. |

## Reproduce a calculation

Run the two-phase example in PowerShell. Each output directory must be new.

```powershell
.\kailong.cmd manual init --demo mix --out output/model
.\kailong.cmd manual validate --config output/model/config.json
.\kailong.cmd manual run --config output/model/config.json --out output/mix
```

You can also install with `pip` on Windows or Linux (inside your GSAS-II Python environment, or with `KAILONG_GSAS` pointing to your GSAS-II folder):

```bash
pip install .            # core CLI (optional extras: [io], [cif], [gui], [ase], [all])
kailong --doctor
kailong-gui              # requires wxPython and matplotlib
```

Open `output/mix/project.klproj` with **Ctrl+O**. See the [manual protocol](docs/manual-api.md), [JSON schema](docs/manual.schema.json) and [joint commands](docs/joint-api.md) for scripted refinements. Run `.\kailong.cmd --verify` to repeat the synthetic controls.

## References and development

- [Ni notebook](notebooks/Demo.ipynb) · [P2 benchmark](notebooks/Benchmark.ipynb) · [Testing](docs/testing.md) · [Related methods and software](docs/related-projects.md)
- [Contributing](CONTRIBUTING.md) · [Conduct](CODE_OF_CONDUCT.md) · [Security](SECURITY.md) · [Roadmap](ROADMAP.md) · [Release procedure](docs/release.md)

Credit [Kailong PDF contributors](AUTHORS.md) and specify the version, preprocessing, model, fit ranges and free parameters. This release candidate is marked **all rights reserved**. See [LICENSE](LICENSE) and [third-party terms](THIRD_PARTY.md).
