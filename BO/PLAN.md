# BO restart: decisions and plan (Dec 2026)

## Decisions
- **Solvent FF: fftool / OPLS-AA db EC + DMC, fixed.** Only tested set that keeps the EC preference at the same ion
  treatment (f_EC fftool 0.675, LigParGen 0.22, Soetens 0.49; exp 0.704); densities all within ~3%.
  Caveat: the DMC is a transfer of the OPLS carbonate block (methyl charge by neutrality), not a published set.
  Evidence: `tests/solvent-ff/solvent-ff-results.xlsx`.
- **Per-atom LJ preferred, pair-specific only if needed** (supervisor 7 Dec: accuracy for this system > transferability).
  x* with per-atom Li (sigma_Li x0.7325) but its F-solvent x0.952 scale kept: theta 0.85. Evidence: `tests/old-BO/old-BO-results.xlsx`.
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

### Result (11 Dec): pass, with caveats
Rounds 0-1 (20-box), then the 4 best on the 60-box: 5 ns NPT (theta) + 20 ns NVT (D +YH vs exp). One seed each.
| Point | q | r_LiO | log eps_Li | theta 20 / 60 | D Li | D PF6 | D EC | D DMC | f_EC | CN PF6 | SSIP | Li-F peak |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| r0_p6 (best overall) | 0.747 | 1.807 | -2.10 | 0.15 / 0.53 | +12% | +10% | -1% | 0% | 0.704 | 0.27 | 75% | 1.69 |
| r1_p8 | 0.705 | 1.713 | -1.18 | 0.19 / 0.70 | +11% | +9% | -5% | -4% | 0.703 | 0.13 | 87% | 1.64 |
| r1_p1 | 0.756 | 1.703 | -3.18 | 0.44 / 0.27 | +12% | -9% | -7% | -5% | 0.719 | 0.30 | 72% | 1.60 |
| r1_p6 | 0.747 | 1.739 | -2.36 | 0.30 / 0.62 | 0% | 0% | -6% | -1% | 0.711 | 0.25 | 77% | 1.65 |
| x* (r9_m3, 5 x 100 ns NVT) | 0.86 | 1.75 | - | - / 0.02-0.32 (3 seeds) | -10% | -23% | -19% | -17% | 0.710 | 0.20 | 81% | 1.74 |

f_EC, CN PF6, SSIP and Li-F are from the NVT. Statistical error on D: ions 8-9%, solvent 2%.
- Structure-only fit gives all D within ~12% of exp; q lands at 0.70-0.76 (x* 0.86).
- The D gain is not shown to come from per-atom LJ itself: much of it is the lower q. x* terms at q 0.78 already give
  Li -7%, PF6 0%, EC -12%, DMC -13%, but CN PF6 0.08 (below window). Per-atom keeps pairing in range at low q.
- Conductivity not run. Nernst-Einstein estimate from these D and q (q^2 D): r0_p6 ~9.7, x* 9.5 mS/cm, i.e. no gain
  expected from faster ions alone, because the lower q^2 cancels it.
- Caveats: sigma_FP on its 2.70 floor (below published 3.0-3.12); contacts short (Li-F 1.60-1.69 vs exp 2.03;
  r0_p6 Li-O 1.81 EC / 1.84 DMC vs 1.90 / 2.08).
- eps_Li: no visible effect on structure or D Li (1.76-1.98e-10 over two decades of eps, within the ~8% noise). EC residence 940 / 800 / 810 /
  510 ps for r_LiO 1.70 / 1.71 / 1.74 / 1.81, roughly following r_LiO rather than eps. Three points with q also varying: not a clean eps test.
- 20-box -> 60-box: density within 0.06%, f_EC within 0.02; theta ranking changes, so the four are tied on structure.
- Files: tests/atom-only-BO/finals (result.json; FINAL-selfD-NPT.txt; <point>/NVT/FINAL-analyse.txt).

## Real BO (after the test)
- Improved flow: contact distances (exp Li-O(EC) 1.90, Li-O(DMC) 2.08, Li-F 2.03 A; x* is 0.15 / 0.3 A short),
  SSIP/CIP/AGG, transport, revised windows and bounds. New objective -> re-score x* from its trajectories (analysis only).
- Box: 60-box throughout unless a combination pays off. Options: (1) staged: early rounds on 20-box, then 60-box BO
  with narrowed bounds; (2) GP on the 60 - 20 offset; (3) full multi-fidelity GP. Transport and AGG stay at 60.
- Contact windows (9 Dec, from round 0): add Li-O and Li-F RDF peaks as target windows (already in result.json
  "contacts"), and where possible design the parameter space so unphysical contacts are not sampled at all.
  Round 0 lesson: per-atom sigma_FP couples Li-F to anion-solvent size; best point (p6, theta 0.15 on 20-box) sits on
  sigma_FP 2.70 floor with Li-F peak 1.74 A (exp 2.03; x* measured 1.74 via its direct sigma_LiF 2.21).
  Wall vs measured peak (33 peaks, 11 runs): LJ +2 kcal predicts Li-O well (+0.03, SD 0.03) but not Li-F
  (+0.09, SD 0.07; up to +0.25 at soft large-sigma_FP walls). LJ + Coulomb pair minimum (scaled charges) + ~0.17 A
  predicts both (SD 0.02 O / 0.05 F) -> better coordinate for a Li-F radius if one is used. Empirical calibration only.
  Round-1 check: offset 0.15 (O) and 0.12 (F), so +0.17 overestimates short Li-F contacts by ~0.05 A.
- Self-D from the 5 ns 60-box NPT is a usable screen. Solvent and PF6 within ~4% of NVT (x* 5-seed mean, and the
  finals). Li: x* 5-seed mean -15%; finals +2 / +13 / -9%.

### Real-BO design thoughts (9 Dec, not decided)
- **Targets:** density, CN EC/DMC, f_EC; SSIP fraction instead of CN(PF6) (wide window, only if a LiPF6 EC/DMC ~1 M
  Raman/IR value exists); AGG vs CIP only if experiment exists. Self-D of every species. Final stage: Onsager
  (conductivity, ionicity) as a window on finalists only, not in the GP loop (slow to converge, noisy).
- **Contacts:** Li-O through r_LiO bounds; Li-F (and other ion-ion / ion-solvent contacts) as strong window terms
  where the parameter space cannot exclude them. Expected Li-F window vs density tension = the evidence for an
  F-solvent pair fix.
- **r_LiO bound + Li-O window (both, different jobs):** bound = cheap pre-run exclusion of unphysical walls (LJ-only
  wall predicts the Li-O peak to +0.03 A, SD 0.03); window = the measured check, graded and GP-modelled. Keep the
  bound wider (published-set range) than the window (experiment 1.90 EC / 2.08 DMC +- tol) so the window, not a hard
  edge, does the selecting. Li-F: window only (no parameter coordinate). Contacts pin sigma terms, not eps terms:
  eps_Li / eps_F / solvent eps keep literature-range bounds until transport pins them.
- **CN EC / CN DMC windows vs f_EC:** f_EC = CN_EC/(CN_EC+CN_DMC), so the windows are linked: CN windows imply an
  f_EC range, and the effective window is the intersection (a stated window may not be the real one). Set them
  consistently, or replace CN_EC + CN_DMC by CN_solvent(total) + f_EC (independent, no double weighting).
- **Parameters:** Li (r_LiO, eps_Li), q, sigma_F -> eps_F -> F-solvent pair multiplier -> solvent eps scale (last;
  breaks "solvent fixed", needs neat EC/DMC re-check). Pair corrections as multipliers with 1.0 = per-atom (nested),
  so earlier evals stay valid training points (render_params.py would need an optional cross-term block).
- **Keep eps_Li free in the final BO (Michael, 11 Dec),** although the per-atom test shows no effect on structure or
  D Li: published eps_Li spans ~4 decades, so it needs investigating, and the final BO adds targets that may restrict
  it (ionicity, conductivity, pairing, contact windows). If it is still flat there, that is itself a result.
- **Solvent D:** slow only salt-free (-20 to -30%); in salt q ~0.7-0.75 brings it to exp (q 0.7: EC +13%,
  DMC +5% +YH), so absolute D of every species can be targeted with the solvent fixed (see Dynamics).
- **theta with many terms:** current theta = sum of (err/tol)^2 terms, so ~10 terms makes "theta < 1" much stricter.
  Decide: pass = every term < 1 (max), or normalised sum; include sim noise in the D tolerances.
- **Box / fidelity (leaning):** 60-box 5 ns NPT for every eval (as old BO), NVT only for promoted points. 20-box
  saves only ~1.5x (needs 10 ns vs 5 ns for similar noise) and adds a 20->60 offset; 60-box gives better ion D.
  20-box self-D (rep_s1-s3, FINAL-selfD-replicates.txt): seed SD 6-11%, YH = 13-34% of D -> screen only.
- **Model: one GP per observable (composite BO)** instead of one GP on log(1+theta).
  Each GP models a raw observable (log D, logit for fractions); at a candidate x, draw ~1000 samples from every GP,
  push each through the theta formula -> distribution of theta -> EI (or P(theta<1)) by Monte Carlo; predicted theta
  (mean) picks finalists. Acquisition idea is unchanged (EI on theta, kriging-believer batches); only the model
  under it changes.
  Why: observables are smooth where theta is kinked and spans 0.1-25; each observable gets its own noise (density
  precise, D noisy); transport GPs can train on promoted runs only (multi-fidelity ladder without a formal MF-GP);
  tolerances/windows/terms change without retraining; shows which observable blocks.
  Cost: ~10 small GPs (trivial); independent GPs ignore correlations (acceptable); suggest.py model part rewritten,
  evals/render/ingest unchanged (evals.csv must keep all raw observables).

## Cross-salt strategy (LiPF6 -> LiFSI, LiOTf)
1. LiPF6 BO -> Li+ and q. 2. Transfer to LiFSI/LiOTf with sigma_F at CL&P; if acceptable, anion-only BO per salt.
3. Only if a salt fails: joint refinement (shared Li+, q; per-salt anion), alternating rather than one large BO.
Needed first: ion-pairing targets for FSI/OTf as CIP/AGG fractions (CN overcounts); OTf has no solvent-D reference.

## Dynamics
- Salt-free fftool solvent is already slow vs Uchida (20 ns NVT): neat DMC -30%, x_EC 0.663 EC -19%, DMC -21%.
  In salt the charge scale fixes it: q 0.7 (non-polar/lipf6-0.7, 60-box 20 ns NVT, +YH) EC +13%, DMC +5%,
  Li +38%, PF6 +24%; x* (q 0.86) EC -19%, DMC -17%. Solvent in salt is slowed mainly by Li binding, which q weakens.
  So absolute solvent D can be a target with the solvent fixed; note for the report that scaled charges partly
  compensate a slow neat solvent (-20 to -30% salt-free).
- Handles: q is the only one shown to move D (x* 0.86 -> 0.78: PF6 -23 -> 0%, EC -19 -> -12%). r_LiO seems to change EC
  residence but not D Li; eps_Li no effect seen. Untested: anion-solvent eps (D anion), solvent eps scale (last).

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

### Idea (9 Dec, to discuss): brute-force polar optimisation with short runs
Very short Drude NPT runs (< 0.5 ns) as a cheap structural screen (density, CN, f_EC, contact distances).
- For: Drude density plateaus in ~0.2 ns here; contact distances and density converge fast.
- Against: Li shell exchange is ~ns (residence times), so CN / f_EC after 0.5 ns still remember the packed start;
  CN PF6 needs pairing events. Expect bias + large noise on exactly the terms that discriminate.
- Possible fixes: warm-start each point from an equilibrated neighbour (not packmol), drop the first ~0.2 ns,
  20-box, let the GP carry the noise, confirm finalists with long runs. Test first: run one point 0.5 ns vs 3 ns
  and compare CN/f_EC.

## For the meeting (Fri 11 Dec, 12:30)
- Which model does the BO run on: non-polar, or full Drude (several times the cost)?
- Full Drude density: is a sigma scale beyond 0.985 (or tuned K_LJ) acceptable?
- Neat solvent is 20-30% slow salt-free but correct in salt at q ~0.7-0.75: acceptable to state as partial
  compensation by the charge scale?
- DMC.ff origin: OPLS-db carbonate transfer.

## Run queue (11 Dec)
| Run | Folder | Status / next |
|---|---|---|
| Per-atom BO test | BO/tests/atom-only-BO | rounds 0-1 and 60-box finals done: pass (see Result) |
| NVT 20 ns, r1_p6 (last of 4) | BO/tests/atom-only-BO/finals/r1_p6/NVT | running |
| OPLS&Pol + sigma x0.985 NPT 3 ns | polar/NPT-runs/full-lipf6-oplspol-sigma0.985 | running on the other PC; density vs 1.248 / 1.289 |
| sqrt(K) partial NVT 30 ns | polar/NVT-runs/lipf6-sqrtK | on hold |
Done: OPLS&Pol NPT and neat DMC; fftool neat DMC and x_EC 0.663 NVT (FINAL-*.txt in each folder).
Local launch: `OMP_NUM_THREADS=1 mpirun -np 16 --bind-to none ~/lammps/build/lmp -sf omp -pk omp 1 -in <input>`
