# NP_TMcode: changes from v0.11.1 (2026/11/21) to v1.0.0-pre (2026/12/21)

## Versions
- The version is now **1.0.0-pre**: 1.0.0 will be the first release with the model builder GUI, after the open roadmap items.

## New features
- **Model builder GUI** (`model_builder.py`, needs PySide6):
  - opens and saves the YAML configurations, with a settings panel for each part of the model;
  - 3D view of the particle, table of memory requirements, random particles, overlap checks;
  - tab of optical functions (plots the files and lists their problems), sphere types for spheres added by hand;
  - a manual section with screenshots;
  - view controls asked by users: background colour, Reset and Along x/y/z buttons, Export view.
- **`model_maker.py`**:
  - its logic is now a module (`nptm_model.py`) shared with the GUI;
  - stops on overlapping spheres and spheres outside an inclusion's coating;
  - `LOOSE` is the default random generator;
  - random particles grow consistently with the seed.
- **The programs check the particle model** as the scripts do before calculating: layer radii, inclusion rules, `np_sphere` with more than one sphere.
- **Double-double precision inversion** (`USE_QUADRUPLE=1`) on the GPU through OpenMP offload, for ill-conditioned matrices in `np_cluster` and `np_inclusion`. It is included in the memory estimates, the scripts and the GUI.
- **`filter_constants.py`** rewritten to select only tabulated wavelengths, by interpolation error. It handles several files on one common grid, and has tests.
- **`configure`**: `--with-cflags` adds compiler flags, and `configure.log` starts with the command line.

## Bug fixes: wrong results
- **FRFME with an aberration plane (SPD > 0)**: `wamff()` used uninitialized transmission factors, and `d` exponents in the input were misread. Runs with SPD > 0 now agree with FORTRAN.
- **Sphere radii by type** in `np_cluster` and `np_inclusion` were wrong when type numbers didn't match the first sphere of each type.
- **`model_maker.py`**:
  - dielectric constants of layered types;
  - sphere types missing or out of order in the scatterer file;
  - `GRID` mode silently mixing files with different wavelengths;
  - `tolerance`, `make_3D` and random inclusions.
- **`XI` read from HDF5 results** was `VK`.
- **`np_cluster` with MAGMA offload**:
  - `INVERSION=RBT` did not invert the matrices; it now uses LU;
  - the refinement started from a stale matrix.

## Bug fixes: errors and crashes
- Failed scales and NaN results now give warnings and exit status 1, instead of finishing with status 0.
- **`np_trapping`**:
  - crashed with forces only or torques only;
  - `PRECOMPUTED=` file, missing files, and input checks before the long FRFME stage;
  - timing log.
- Output arrays larger than `INT_MAX` values now stop the run before it starts.
- Sphere centres at a tiny distance from the origin: the scripts write 0 and the programs warn.
- Windows line ends in input files.
- No files left behind by a run that stops during set-up; single error tags.
- In offload-only builds, each MPI process now uses its own GPU (it was always GPU 0).

## Build and `configure`
- Stops on a MAGMA/LAPACK integer-size mismatch.
- HDF5 paths from environment modules.
- Offload test with the standard headers, and clang detection.

## Code quality and testing
- No `-Wall` warnings left with g++ in the serial, MPI and offload builds, and the few clang ones are fixed; variable-length arrays replaced.
- New CI job with address and undefined-behaviour sanitizers, plus trapping test data with SPD > 0.
- CI skips draft pull requests.

## Documentation
- Manual:
  - reference frame, angles and polarization, from a user's test;
  - meaning of `XI` and `VK` in the output;
  - new examples with the particle in water.
- `convergence.sh` works where only `python3` exists.
