# External software and acknowledgments

Kailong PDF calls software installed in the user's own environment. The source and Windows archives contain Kailong code, a Windows launcher in the application build, synthetic examples and manuals. The archives do not install the following projects.

| Project | Role |
| --- | --- |
| [GSAS-II](https://github.com/AdvancedPhotonSource/GSAS-II) | Space groups, lattice functions, scattering factors and selected raw readers. Cite the GSAS-II version used. Kailong implements its own fitting procedure. |
| [ASE](https://ase-lib.org/) | Optional structure generation and P2 geometry checks in a separate interpreter. |
| [Python](https://www.python.org/), [NumPy](https://numpy.org/), [SciPy](https://scipy.org/) | Interpreter, arrays, transforms, interpolation and optimization. |
| [PyCifRW](https://pypi.org/project/PyCifRW/), [Pillow](https://python-pillow.org/), [h5py](https://www.h5py.org/) | Structure and selected detector and HDF5 readers. |
| [wxPython](https://wxpython.org/), [Matplotlib](https://matplotlib.org/) | Native user interface and plots. |
| [Microsoft Edge](https://www.microsoft.com/edge), [pypdf](https://github.com/py-pdf/pypdf), [Microsoft C# compiler](https://learn.microsoft.com/dotnet/csharp/language-reference/compiler-options/) | Local generation of documentation and the Windows launcher. |

Consult each upstream project for its terms and citation guidance. Related programs listed in the [comparison](docs/related-projects.md) are references. No endorsement or affiliation is implied. The synthetic CIFs, signals and generation parameters are recorded in [src/examples_synthetic.py](src/examples_synthetic.py).
