# Project: Topics in Computer Science

**Topics in Computer Science Project.** Algorithmic Molecular Dynamics Force-Field Parametrisations for Optimised Ion Dynamics (in Lithium-ion Battery Electrolytes)  

## Overview and Project Structure

```
md-project/
├── analysis-scripts/          # shared analysis scripts (baseline, MSD bootstrap/loglog/blocks, cn_blocks,
│                              #   thermo/density checks, onsager, shell_analysis) + reference_data.json
├── initial-exploration/
│   ├── charge-scaling/
│   │   ├── basic-scales/      # charge-scaling screen, all three salts (q = 0.6-1.0, 20 ion pairs)
│   │   ├── noise-tests-NVT/   # replicate noise tests (shared equilibration)
│   │   ├── noise-tests-both/  # replicate noise tests (own equilibration)
│   │   ├── box-size/, optimisation-tests/, stat-tests/
│   │   └── templates/, topologies/
│   └── LJ-scaling/            # early Li LJ scaling tests
├── non-polar/                 # q = 0.7 baselines (LiPF6, LiFSI, LiOTf; 60 ion pairs)
│   └── box-size/              # LiOTf 20/60/120 ion-pair Yeh-Hummer test
├── nonpolar-BO/
│   ├── scripts/               # BO pipeline: analyse_run, ingest, bo_objective, suggest, export_gp
│   └── pf6/
│       ├── bo/                # all BO rounds (r0-r10), evals_pf6.csv, bo_config.json
│       ├── finals/
│       │   ├── HPC/           # x* production: 5 x 100 ns NVT replicates + Onsager
│       │   ├── charge-0.78/   # x_M (q = 0.78) production run
│       │   ├── final-NVT/     # x* 50 ns local test run
│       │   ├── final-smallbox/ # x* 20-ion-pair runs
│       │   └── transfer/      # x* under default fftool protocol
│       ├── anion-solvent-tests/, noise-test/
│       └── baseline-topologies/
├── polar/
│   ├── NPT-runs/              # Drude equilibrations (partial: all salts; full: LiPF6)
│   ├── NVT-runs/              # partial (ion) Drude production runs
│   ├── scripts/               # polarizer, scaleLJ, coul_tt (CL&Pol workflow -- THEIR SCRIPTS TAKEN DIRECTLY)
│   └── baseline-topologies/
└── key-results/
    ├── results.xlsx           # collated results (all sheets referenced in the report)
    ├── gp_export/             # GP surfaces/slices from the final 69 BO evaluations
    ├── exemplar-analysis/     # full analysis of one x* replicate (structure -> shell)
    └── R/                     # plotting scripts for report figures
```

The purpose of this repository is to provide the reproducible analysis scripts and exact LAMMPS inputs across the results. However, exact job scripts vary per the system of use.

Restart files and large trajectories are not included. Each run folder keeps its LAMMPS inputs, data files and analysis outputs are not fully traced. They are, however, reproducible if the runs are completed. 
The project overall has amounted to at least 500 GB of data. This is stored and backed up locally, but can be shared upon request. This is why the analysis is not conveniently reproducible. 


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

## AI Use

AI tools were used to clean the repository. In particular, to clean the analysis scripts and give details on their functionality. AI was also used to translate text-file data output into the excel results sheets.
