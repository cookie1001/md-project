# Project: Topics in Computer Science

**Topics in Computer Science Project.** Algorithmic Molecular Dynamics Force-Field Parametrisations for Optimised Ion Dynamics (in Lithium-ion Battery Electrolytes)  

## Overview and Project Structure

```
md-project/
├── requirements.in
├── README.md
├── .gitignore
│
├── charge-scaling/
│   ├── topologies/           # fftool-generated inputs, geometries
│   ├── templates/            # example LAMMPS input, submission script, README on usage
│   ├── scripts/              # analysis scripts specific to this stage
    ├── lifsi-1.0             # signifies lifsi run at charge scale 1.0 (0.6 -> 1.0 for FSI, OTF, PF6)
│   ├── ...
│   └── liotf-0.6
│
├── drude/
│   ├── geometries/
│   ├── force-fields/         # explicit Drude oscillator FF parameter files
│   ├── templates/
│   ├── scripts/
│   └── run_*/
│
├── bayesian-opt/             # placeholder for now
│   └── templates/
│
└── shared/                   # optional — anything genuinely reused across stages
    └── scripts/
```


*make sure to add in a full description and structure at the end!*


## Dependencies

### Python environment
See `requirements.in`. Install with:
    ```pip install -r requirements.txt```

### External tools (not pip-installable)
- **LAMMPS** (version X, built with USER-DRUDE package if using polarizable FF) — https://www.lammps.org
- **fftool** (version/commit) — https://github.com/paduagroup/fftool
- **packmol** (version X) — https://m3g.iqm.unicamp.br/packmol/

Install these separately and ensure they're on your PATH, or set explicit paths.

