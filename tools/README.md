# Contents 

This `tools` directory contains various tools for use by both developers and users.

Files located at the root of `tools`:
- `Dockerfile`: A docker container definition file used to create an OpenSn image with a Ubuntu 24.04 base.

### Tools for Developer

Files are located in `tools/developer`.

A description of the files or sub-directory is given in the table below.

| File or Directory  | Description                                                                                    |
|--------------------|------------------------------------------------------------------------------------------------|
| `lsan.supp`        | Leak sanitizer suppression file (used in git workflows)                                        |
| `ignorelist.txt`   | List of source-level entities that should be ignored by sanitizers (used in CMakepresets.json) |
| `check-spack-floors.py` | Checks that the Spack recipe's dependency floors are at least those in `cmake/OpenSnDependencyVersions.cmake` (used in git workflows) |
| `test_check_spack_floors.py` | Tests for `check-spack-floors.py` (used in git workflows) |

### Scaling Studies

Files are located in `scaling`.

A description of the files or sub-directory is given in the table below.

| File or Directory | Description |
|-------------------| ----------- |
|  `scaling`        | OpenSn scaling studies (see `README` for each study for details) |

### Cross-Section Generation

Files are located in `xs`.

A description of the files or sub-directory is given in the table below.

| File or Directory | Description |
| ----------------- | ----------- |
| [XS README](./xs/MGXS_README.md) | Description of the contents of the `xs` directory |

### Numerical Analysis

Files are located in `analysis`.

| File or Directory | Description |
| ----------------- | ----------- |
| `cmfd_fourier_analysis.py` | Fourier analysis of CMFD with one sweep per update: convergence rate against coarse-cell thickness (see its docstring) |

### Angular Quadrature Plotting

Files are located in `ang_quad_plotting`

A description of the files or subdirectory is given in the table below.

| File or Directory | Description |
| ----------------- | ----------- |
| `sldfe_plot_quadrature.py` | Python script for plotting angular discretization (see [SLDFE Plotting README](./ang_quad_plotting/README.md)) | 

[Return to OpenSn](../README.md)
