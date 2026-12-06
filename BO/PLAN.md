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
  Run a production only if density comes back within ~2%. Result: stopped early at 0.235 ns (plateaued); density
  1.238 +/- 0.002 (-3.9%, vs -6.5% unscaled); quick CN EC/DMC/PF6 2.93/1.31/0.65, f_EC 0.69 (indicative). The fix works
  but is not enough, so no production on this model.

### Open issue (deal with later): solvent parameters in the polarisable models
- **Why fftool/OPLS solvent charges are not used with Drudes in principle:** fixed-charge OPLS partial charges are an
  effective set that already absorbs some polarisation implicitly. Adding Drudes on top double-counts polarisation (in
  the electrostatics, beyond what K_LJ removes from the LJ). Drude models need charges derived for that purpose: OPLS&Pol
  uses RESP charges (SI Table 7: EC carbonyl O -0.6461, DMC -0.6592) with OPLS-AA LJ, and validates neat densities
  (SI Table 12: EC 1.316, DMC 1.067 g/cm3).
- **Mismatch in what was built:** OPLS&Pol pieces (polarisabilities SI Table 9, r_COM SI Table 10, fragment dipoles in
  fragment.ff: EC 6.04 D, DMC 1.08 D = RESP values) were combined with fftool charges (EC 5.34 D, DMC 0.16 D). So K_LJ was
  computed for RESP-charged molecules but applied to fftool-charged ones.
- **Effect per model:**
  - Non-polarisable models (x*, all BO and screening): unaffected (no OPLS&Pol parameters).
  - Original partial Drude PF6/FSI/OTf: unaffected by this mismatch (no K scaling was applied at all; their issue is the
    missing epsilon scaling).
  - Partial sqrt(K) LiPF6: K for PF6-solvent is dominated by the PF6 charge term; consistent fftool dipoles would change
    sqrt(K) 0.614 -> 0.630 (EC, +2.6% in eps) and 0.699 -> 0.702 (DMC, +0.4%). Minimal, but arguably the partial model
    should also use the OPLS&Pol solvent for full consistency.
  - Full Drude: affected most. Solvent-solvent K: EC-EC 0.46 (0.52 with fftool dipoles), EC-DMC 0.62 (0.68), DMC-DMC 0.97
    (~1.00): solvent cohesion over-removed, plus the polarisation double counting above -> likely cause of -6.5% density.
- **Consequence:** a full-polarisable baseline should essentially be the OPLS&Pol model itself (its RESP solvent charges,
  OPLS-AA LJ, Table 9/10 Drude parameters; CL&Pol ions), rebuilt with polarizer / scaleLJ / coul_tt. Check which LJ
  (e.g. H 2.50/0.030 vs fftool 2.42/0.015) and whether sigma x0.985 is used in the paper. The partial models could arguably
  also take the OPLS&Pol solvent; decide whether the consistency gain is worth losing direct comparability with the
  fftool-solvent non-polarisable models.
