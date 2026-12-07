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
- **Supervisor reply (7 Dec 2026):** keep DMC.ff (he also found LigParGen DMC over-coordinates Li, scaled its charges
  x0.7; expects LiPF6 shell ~3 EC + 1 DMC). Per-atom LJ preferred, pair-specific fine if per-atom is not enough:
  accuracy for this system matters more than transferability. Prefers the fully polarisable model with its density
  fixed (sigma x0.985 acceptable) over the original non-polar model.

## Parameter hierarchy
| Level | Parameters | Shared across salts |
|---|---|---|
| Li+ (per-atom) | sigma_Li (+ eps_Li if dynamics need it) | yes |
| Ion charge scale | q | test shared first (ECC = property of the medium) |
| Anion (pair class) | s_anion: sigma x s for every anion atom x solvent atom pair | per salt, prior centred on 1 |
| Only if data require | Li+-anion contact correction (NBFIX-style, documented) | per salt |
| Only if solvent itself is slow | solvent-solvent eps scale (breaks "solvent fixed") | - |

Add a parameter only when a diagnostic shows the residual it fixes (identifiability, not dimension, is the risk).

## First BO: LiPF6, per-atom only, structure only
- Non-polar, fftool solvent fixed. Parameters: sigma_Li, eps_Li, q, sigma_F (eps_F optional); P fixed.
  No anion-solvent scale, no pair corrections. Bounds centred on CL&P, wide enough to reach sigma_Li ~0.73; sigma_F
  free on both sides of 1 (risk: Li-F too close, as in the rewrite test).
- Objective: rev4 structure terms as in the report, no diffusion term, so theta compares directly with x*.
- Set the success criterion before running (e.g. theta close to x* and CN PF6 >= ~0.9).
- Pass -> per-atom model, go to the cross-salt strategy. Fail -> add s_anion (hierarchy above): shown to be needed.

## Cross-salt strategy (LiPF6 -> LiFSI, LiOTf)
1. LiPF6 BO in the per-atom space -> Li+ candidate (expect close to x*).
2. Transfer test: LiFSI, LiOTf with that Li+ and q, s_anion = 1. If theta acceptable -> anion-only BO per salt (1-2 params).
3. Only if a salt fails: joint refinement, shared (sigma_Li, eps_Li, q) + per-salt anion params, theta summed over salts;
   alternate (per-salt anion BO with Li fixed <-> update shared) rather than one 7-9-D BO.

Before starting: ion-pairing target for FSI/OTf as CIP fraction (they aggregate; CN overcounts) and literature values
for it; OTf has no solvent-D reference and its viscosity is an estimate (dynamics indicative only).

## Dynamics (if structure fits but D is off)
- Diagnosed (7 Dec 2026, `tests/solvent-ff/solvent-ff-results.xlsx`, "Neat solvent D"): salt-free fftool solvent is
  already too slow vs Uchida (298 K): neat DMC -34%; x_EC 0.663 EC -19%, DMC -21% (indicative, 5 ns NPT). This matches
  the solvent errors in the x* electrolyte (EC -19%, DMC -17%), so the slow solvent is a solvent-FF property; ion
  parameters cannot fix it. Relative to that solvent, x* ions (Li -10%, PF6 -23%) are roughly in line.
  At q 0.7 the solvent looks right (EC +14%, DMC +5%) only because weak ion-solvent interactions mask it; structure
  does not favour q that low.
  -> If dynamics enter the objective, either accept a solvent-limited D (compare ion D relative to solvent D), or relax
  "solvent fixed" with a solvent-solvent eps (or global LJ) scale; discuss with supervisor first.
- Handles, in order: eps_Li (shell stickiness, residence, D(Li)); anion-solvent eps scale (D(anion));
  solvent-solvent eps scale only as a last resort.
- Bring dynamics into the objective via multi-fidelity: cheap NPT structure every eval + sparse longer NVT for D.

## Polarisable side-tests (in polar/)
Priority raised (supervisor, 7 Dec): goal is a full Drude model with density fixed. sigma x0.985 alone leaves -3.9%;
next decision depends on the OPLS&Pol electrolyte plateau and the neat-DMC check.
- Partial Drude models had **no eps scaling** (fragment file lacked solvents). LiPF6 rerun with sqrt(K) on PF6-solvent
  set up: `polar/NPT-runs/partial-lipf6-sqrtK` (3 ns NPT) -> `polar/NVT-runs/lipf6-sqrtK` (30 ns NVT).
- Full Drude LiPF6 with sigma x0.985 (CL&Pol density fix) set up: `polar/NPT-runs/full-lipf6-sigma0.985` (3 ns NPT).
  Run a production only if density comes back within ~2%. Result: stopped early at 0.235 ns (plateaued); density
  1.238 +/- 0.002 (-3.9%, vs -6.5% unscaled); quick CN EC/DMC/PF6 2.93/1.31/0.65, f_EC 0.69 (indicative). The fix works
  but is not enough, so no production on this model.

### Open issue: solvent parameters in the polarisable models (corrected 7 Dec 2026)
- **CL&Pol method:** keep the fixed-charge CL&P/OPLS charges, add Drudes, and remove double-counted induction via K_LJ
  on the LJ only. Fragment dipoles in fragment.ff are QM properties of the molecule (CL&Pol: MP2/cc-pVTZ), not dipoles
  of the FF charges. So fftool charges + Drudes + K_LJ is a legitimate CL&Pol-style build, and using OPLS&Pol's
  EC/DMC dipoles (6.04 / 1.08 D) and r_COM with fftool charges is what the scheme expects.
  (An earlier note here claiming electrostatic double counting and a "dipole mismatch" was overstated and is withdrawn.)
- **Why OPLS&Pol pieces were needed:** CL&Pol provides the ion fragments (PF6, FSI, OTf) but, as far as checked, no
  EC/DMC fragment data (dipoles, dimer r_COM); fragment.ff marks EC/DMC "from opls and pol".
- **Two legitimate full-Drude variants, both too dilute in the EC-rich 1 M electrolyte:**
  - CL&Pol-style (`initial-lipf6`: fftool solvent, CL&Pol ion alpha): density -6.5%; sigma x0.985 -> -3.9%.
  - OPLS&Pol as published (`full-lipf6-oplspol`: RESP charges SI Table 7, LigParGen OPLS-AA LJ, Li 1.506/0.165,
    OPLS&Pol alpha; K reproduces SI Table 10): 3 ns NPT done (8 Dec): density 1.248 (-3.2%, plateaued); CN EC/DMC/PF6
    3.27/0.74/0.006, f_EC 0.82, SSIP 0.997 (no pairing; matches supervisor's ~3 EC + 1 DMC but over-favours EC);
    indicative D +YH Li -3%, PF6 0%, EC -22%, DMC +31%. Best density of the full variants, still too dilute.
  OPLS&Pol only validated LiPF6:EC:DMC 1:3:7 (DMC-rich) on solvation/speciation, and densities for neat solvents
  (SI Table 12: DMC 1.067, EC 1.316); no LiPF6/carbonate electrolyte density is reported.
  Shared deficit points at the model class in EC-rich electrolytes (strong K_LJ cuts EC-EC 0.45, EC-PF6 0.37),
  not a build error. Check: `polar/NPT-runs/oplspol-DMC` (neat DMC, target 1.067) -> confirms the build if reproduced.
- **Partial models:** CL&P ions + CL&Pol Drude layer + fixed-charge solvent = consistent CL&Pol ion model.
  Original PF6/FSI/OTf runs lacked eps scaling. sqrt(K) LiPF6 NPT (3 ns): density 1.282 (-0.5%), CN EC/DMC/PF6
  2.97/1.52/1.00, f_EC 0.66, SSIP/CIP/AGG 0.35/0.41/0.24, indicative D Li/PF6 -57/-66% (unscaled: -60/-70%):
  more pairing, small speed-up. sqrt(K) is an analogy (one partner polarisable): report as a sensitivity test.
  Production (30 ns NVT, `polar/NVT-runs/lipf6-sqrtK`) worth running mainly if the OPLS&Pol route also fails.
- Non-polarisable models (x*, BO, screening): unaffected (no Drude parameters).

## For the meeting (Fri 11 Dec 2026, 12:30)
- Which model does the BO run on: non-polar, or full Drude (several times the cost per evaluation)?
- Full Drude density: is a sigma scale beyond 0.985 (or tuned K_LJ) acceptable?
- Slow solvent (~20% salt-free, same in x*): accept solvent-limited D, or allow a solvent LJ/eps scale?
- DMC.ff origin: fftool/OPLS-db carbonate transfer, not CL&Pol.

## Run queue (as of 7 Dec 2026)
| Run | Folder | Command | After it finishes |
|---|---|---|---|
| OPLS&Pol full Drude NPT (DONE 8 Dec: 1.248, -3.2%) | polar/NPT-runs/full-lipf6-oplspol | `lmp -in npt-only.lmp` | analysed, see README |
| OPLS&Pol neat DMC NPT | polar/NPT-runs/oplspol-DMC | `lmp -in npt-only.lmp` (stop ~1 ns if clear) | density vs published 1.067 |
| fftool neat DMC NVT 20 ns | BO/tests/solvent-ff/fftool-DMC-NVT | `lmp -in in.lmp` | solvent D vs Uchida (2.48e-9) |
| fftool EC:DMC 0.663 NVT 20 ns | BO/tests/solvent-ff/fftool-EC-0.663-NVT | `lmp -in in.lmp` | EC/DMC D vs Uchida (0.904 / 1.01e-9) |
| (on hold) sqrt(K) partial NVT 30 ns | polar/NVT-runs/lipf6-sqrtK | copy data.nvt_start.lmp from NPT folder, sbatch job.sh | only if the OPLS&Pol route also fails |
Local launch: `OMP_NUM_THREADS=1 mpirun -np 16 --bind-to none ~/lammps/build/lmp -sf omp -pk omp 1 -in <input>`
