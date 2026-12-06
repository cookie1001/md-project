# BO restart: decisions and plan (Dec 2026)

## Decisions so far
- **Solvent FF: fftool / OPLS-AA database EC + DMC**, fixed, never tuned. Only tested set that keeps the experimental
  EC preference at the same ion treatment (q 0.7, no corrections): f_EC fftool 0.675, LigParGen 0.22, Soetens 1998 0.49
  (exp 0.704). Densities all within ~3%. Evidence: `tests/solvent-ff/solvent-ff-results.xlsx`.
  Caveat to state: the DMC is a transfer of the OPLS carbonate block (methyl charge by neutrality), not a published set.
- **Li+ parameters per-atom, not pair-specific.** x* rewritten as sigma_Li x0.7325 per-atom reproduces it
  (theta 0.85 vs 0.02, structure intact). A per-atom sigma_F instead of the anion-solvent scale fails (Li-F too close,
  CN PF6 0.61). Evidence: `tests/old-BO/old-BO-results.xlsx`.
- Transferability claim = within this base FF (OPLS db solvents + CL&P ions): across salts, composition, T, protocol.
  Corrections do not transfer across solvent charge sets (x* on LigParGen solvents: f_EC 0.09).

## Parameter hierarchy
| Level | Parameters | Shared across salts |
|---|---|---|
| Li+ (per-atom) | sigma_Li (+ eps_Li if dynamics need it) | yes |
| Ion charge scale | q | test shared first (ECC = property of the medium) |
| Anion (pair class) | s_anion: sigma x s for every anion atom x solvent atom pair | per salt, prior centred on 1 |
| Only if data require | Li+-anion contact correction (NBFIX-style, documented) | per salt |
| Only if solvent itself is slow | solvent-solvent eps scale (breaks "solvent fixed") | - |

Add a parameter only when a diagnostic shows the residual it fixes (identifiability, not dimension, is the risk).

## Cross-salt strategy (LiPF6 -> LiFSI, LiOTf)
1. LiPF6 BO in the per-atom space -> Li+ candidate (expect close to x*).
2. Transfer test: LiFSI, LiOTf with that Li+ and q, s_anion = 1. If theta acceptable -> anion-only BO per salt (1-2 params).
3. Only if a salt fails: joint refinement, shared (sigma_Li, eps_Li, q) + per-salt anion params, theta summed over salts;
   alternate (per-salt anion BO with Li fixed <-> update shared) rather than one 7-9-D BO.

Before starting: ion-pairing target for FSI/OTf as CIP fraction (they aggregate; CN overcounts) and literature values
for it; OTf has no solvent-D reference and its viscosity is an estimate (dynamics indicative only).

## Dynamics (if structure fits but D is off)
- First diagnose: D(EC), D(DMC) of the salt-free fftool runs vs neat-solvent experiment. Slow neat solvent -> solvent FF
  viscosity (ion params cannot fix it). Correct neat solvent -> ion-solvent coupling.
- Handles, in order: eps_Li (shell stickiness, residence, D(Li)); anion-solvent eps scale (D(anion));
  solvent-solvent eps scale only as a last resort.
- Bring dynamics into the objective via multi-fidelity: cheap NPT structure every eval + sparse longer NVT for D.

## Polarisable side-tests (in polar/)
- Partial Drude models had **no eps scaling** (fragment file lacked solvents). LiPF6 rerun with sqrt(K) on PF6-solvent
  set up: `polar/NPT-runs/partial-lipf6-sqrtK` (3 ns NPT) -> `polar/NVT-runs/lipf6-sqrtK` (30 ns NVT).
- Full Drude LiPF6 with sigma x0.985 (CL&Pol density fix) set up: `polar/NPT-runs/full-lipf6-sigma0.985` (3 ns NPT).
  Run a production only if density comes back within ~2%.
