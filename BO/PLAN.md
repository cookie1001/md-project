# BO restart: decisions and plan (Dec 2026)

## Decisions
- **Solvent FF: fftool / OPLS-AA db EC + DMC, fixed.** Only tested set that keeps the EC preference at the same ion
  treatment (f_EC fftool 0.675, LigParGen 0.22, Soetens 0.49; exp 0.704); densities all within ~3%.
  Caveat: the DMC is a transfer of the OPLS carbonate block (methyl charge by neutrality), not a published set.
  Evidence: `tests/solvent-ff/solvent-ff-results.xlsx`.
- **Per-atom LJ preferred, pair-specific only if needed** (supervisor 7 Dec: accuracy for this system > transferability).
  x* rewritten per-atom (sigma_Li x0.7325) keeps its structure (theta 0.85). Evidence: `tests/old-BO/old-BO-results.xlsx`.
- **Transferability claim** = within this base FF (OPLS-db solvents + CL&P ions). Corrections do not transfer across
  solvent charge sets (x* on LigParGen solvents: f_EC 0.09).
- **Supervisor prefers a full Drude model with density fixed** (sigma x0.985 acceptable) over the non-polar model.

## Parameter hierarchy (add a level only when the previous one fails)
| Level | Parameters | Shared across salts |
|---|---|---|
| Li+ (per-atom) | r_LiO, eps_Li (sigma_Li derived) | yes |
| Ion charge scale | q | test shared first |
| Anion (per-atom) | sigma_F of the contact atom | per salt |
| If per-atom fails | s_anion (anion-solvent sigma scale), then Li-anion contact correction | per salt |
| Last resort | solvent-solvent eps scale (breaks "solvent fixed") | - |

## First BO = per-atom test (LiPF6, structure only) -- `tests/atom-only-BO`, README there
- **Question:** can per-atom Li+/PF6- parameters reach x*-level structure? Same objective (rev4, hash e41a687a3b),
  analysis and GP/EI as the old BO; only the parameter space changes. Flow changes wait until after the test.
- **Parameters:** q_scale 0.6-1.1; r_LiO 1.70-2.15 A; log10 eps_Li -3.4 to -0.4; sigma_FP 2.7-3.45 A.
- **r_LiO:** Li-O(carbonyl) distance where the Li-O LJ = +2 kcal/mol; sigma_Li solved exactly from (r_LiO, eps_Li).
  Same force field, better coordinates: 15 published Li+ sets differ 2x in sigma and 4 decades in eps but all sit at
  r_LiO 1.78-2.08, so the box covers them without unphysical corners. The 2 kcal threshold is only a ruler mark.
  Measured: Li-O RDF peak = r_LiO + 0-0.08 A. Floor 1.70 = simulated Li-O range 1.7-2.0 (Ong et al. 2015); x* 1.75.
- **Why eps_Li is free:** it sets wall stiffness at fixed contact; fixing it at CL&P could give a false fail and
  excludes Dang-like Li+ (OPLS&Pol). Expect a flat GP direction (structure-insensitive); it gets pinned by transport.
- **Anion:** only sigma_FP. PF6 LJ is consistent across the literature (F ~3.0-3.12 A, eps ~0.06); models differ in
  charges (q_scale covers this). sigma_FP not reparameterised as r_LiF: sigma_FP also sizes F against solvent, and an
  independent r_LiF gives sigma_FP 2.0-5.7 A. With its bounds, Li-F follows Li-O (r_LiF = r_LiO -0.15..+0.1); r_LiF
  logged as a diagnostic. eps_FP is the first thing to add if sigma_FP ends on a bound.
- **Box:** search on the 20-pair box (10 ns NPT, 3x cheaper); confirm the 2-3 best (GP posterior mean) on the 60-box
  (old 5 ns protocol, 2-3 seeds). x* 20-box theta is noisy (0.02-2.2 over seeds, f_EC) so 20-box only steers.
- **Pass:** theta < 1 on the 60-box confirmation (rev4: targets met jointly by construction).
  Before calling a fail, check bounds: optimum on a bound -> widen and continue.
- **Next:** pass -> per-atom model; fail -> s_anion, then pair-specific, each with the improved flow.

## Real BO (after the test)
- Improved flow: contact distances (exp Li-O(EC) 1.90, Li-O(DMC) 2.08, Li-F 2.03 A; x* is 0.15 / 0.3 A short),
  SSIP/CIP/AGG, transport, revised windows and bounds. New objective -> re-score x* from its trajectories (analysis only).
- Box: 60-box throughout unless a combination pays off. Options: (1) staged: early rounds on 20-box, then 60-box BO
  with narrowed bounds; (2) GP on the 60 - 20 offset; (3) full multi-fidelity GP. Transport and AGG stay at 60.
- Self-D from the 5 ns NPT equilibration is usable for solvent and PF6 (within ~5%); Li+ ~15% low (not yet diffusive).

## Cross-salt strategy (LiPF6 -> LiFSI, LiOTf)
1. LiPF6 BO -> Li+ and q. 2. Transfer to LiFSI/LiOTf with sigma_F at CL&P; if acceptable, anion-only BO per salt.
3. Only if a salt fails: joint refinement (shared Li+, q; per-salt anion), alternating rather than one large BO.
Needed first: ion-pairing targets for FSI/OTf as CIP/AGG fractions (CN overcounts); OTf has no solvent-D reference.

## Dynamics
- Salt-free fftool solvent is already slow vs Uchida (20 ns NVT): neat DMC -30%, x_EC 0.663 EC -19%, DMC -21%.
  Same as the solvent error in x* (EC -19%, DMC -17%): a solvent-FF property, ion parameters cannot fix it.
- If D enters the objective: compare ion D relative to solvent D, or relax "solvent fixed" (discuss first).
- Handles: eps_Li (Li residence, D Li); anion-solvent eps (D anion); solvent eps scale last.

## Polarisable side-tests (polar/)
- CL&Pol-style full Drude (fftool solvent): density -6.5%; sigma x0.985 -> -3.9%.
- OPLS&Pol as published: density 1.248 (-3.2%); f_EC 0.82, almost no pairing. Neat DMC 1.0670 = published, so the
  build is right and the deficit is the model in an EC-rich 1 M electrolyte (paper validates only 1:3:7, no density).
  Paper protocol: 5 nm box, 10 ns NPT + 20 ns NVT, 1 fs, 12 A, Dang Li+.
- Running next: OPLS&Pol + sigma x0.985 (`polar/NPT-runs/full-lipf6-oplspol-sigma0.985`); production only if
  density within ~2%.
- Partial Drude + sqrt(K) PF6-solvent: density -0.5% but strong pairing, ion D -57/-66%. Sensitivity test only;
  30 ns NVT on hold unless the OPLS&Pol route fails.
- Fragment dipoles in CL&Pol are QM properties, so fftool charges + Drudes + K_LJ is a legitimate build.

## For the meeting (Fri 11 Dec, 12:30)
- Which model does the BO run on: non-polar, or full Drude (several times the cost)?
- Full Drude density: is a sigma scale beyond 0.985 (or tuned K_LJ) acceptable?
- Slow solvent (~20-30% salt-free): accept solvent-limited D, or allow a solvent eps scale?
- DMC.ff origin: OPLS-db carbonate transfer.

## Run queue (9 Dec)
| Run | Folder | Status / next |
|---|---|---|
| Per-atom BO test | BO/tests/atom-only-BO | ready for round 0 (README "Process") |
| OPLS&Pol + sigma x0.985 NPT 3 ns | polar/NPT-runs/full-lipf6-oplspol-sigma0.985 | to start; density vs 1.248 / 1.289 |
| Round 0: 3 replicates (per-atom x*) + 8 Sobol, 20-box 10 ns | BO/tests/atom-only-BO (run_round0.sh here/other) | set up 9 Dec; replicate f_EC SD decides 20- vs 60-box search |
| sqrt(K) partial NVT 30 ns | polar/NVT-runs/lipf6-sqrtK | on hold |
Done: OPLS&Pol NPT and neat DMC; fftool neat DMC and x_EC 0.663 NVT (FINAL-*.txt in each folder).
Local launch: `OMP_NUM_THREADS=1 mpirun -np 16 --bind-to none ~/lammps/build/lmp -sf omp -pk omp 1 -in <input>`
