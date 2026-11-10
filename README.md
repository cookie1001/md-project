# Project: Topics in Computer Science

**Topics in Computer Science Project.** Algorithmic Molecular Dynamics Force-Field Parametrisations for Optimised Ion Dynamics (in Lithium-ion Battery Electrolytes)  

## Overview and Project Structure

```
md-project/
CREATE AT END
```

The purpose of this repository is to provide the reproducible analysis scripts and exact LAMMPS inputs across the results. However, exact job scripts vary per the system of use.


## Dependencies

### Python environment
See `requirements.in`. Install with:
    ```pip install -r requirements.in```

### External tools (not pip-installable)
- **LAMMPS** (patch_30Sep2026) — https://www.lammps.org
- **fftool** — https://github.com/paduagroup/fftool

Install these separately and ensure they're on your PATH, or set explicit paths. fftool simply needs to be cloned for the script. LAMMPS must be built. We use the following build for PC runs, and used Adelaide University's HPC also (which used its own build):

```
cmake -C ../cmake/presets/most.cmake -D BUILD_MPI=yes -D BUILD_OMP=yes -D PKG_OPENMP=yes -D PKG_OPT=yes ../cmake
```

