# Per-atom-only LiPF6 BO (structure only)

See BO/PLAN.md, "First BO". Non-polar model, fftool/OPLS solvent fixed, no diffusion term.

## Purpose
One question: can **per-atom** Li+/PF6- parameters reach the structural fit of x* (which used pair-specific Li-O/Li-F
sigmas and an anion-solvent scale)? Everything except the parameter space is kept identical to the old BO
(nonpolar-BO/pf6/bo): same system (searched on the 20-box, judged on the 60-box; see "Box size"; 10 ns NPT on the 20-box, old 5 ns on the 60-box), analysis, rev4 objective (hash e41a687a3b) and GP/EI settings.
So theta compares directly with x* (r9_m3: 0.03 / 0.02 / 0.32 over seeds) and the Li-per-atom rewrite of x* (0.85).

**Do not change the flow during this test.** A different theta must come from the parameter space alone.
- Safe now (theta of a point unchanged): automating render -> lmp -> analyse -> ingest, batch/parallel runs, logging, plots.
- After the test: objective changes (new terms, weights, windows, transport), protocol (run length, box, timestep,
  analysis window, cutoff method), GP/acquisition settings.

## Parameters (bo_config.json)
Per-atom (diagonal) LJ only; every cross term comes from `pair_modify mix geometric`. No pair-specific terms, no
anion-solvent scale.
| param | bounds | CL&P | notes |
|---|---|---|---|
| q_scale | 0.6-1.1 (round 0: 0.7-0.95) | 1.0 | Li, P, FP together; init range from the old GP band ~0.77-0.91 |
| r_lio | 1.70-2.15 A | 2.047 | Li-O(carbonyl) contact distance (below); sigma_Li derived. x* per-atom 1.752 |
| eps_li_log10 | -3.4 to -0.4 (0.0004-0.40 kcal/mol) | -1.738 (0.0183) | log scale; wall stiffness at fixed r_lio |
| sigma_fp | 2.7-3.45 A | 3.12 | moves Li-F, F-solvent, F-F together; x* anion-solvent x0.952 ~ 2.83; eps_FP and P fixed |

### Li+ reparameterisation: (r_lio, eps_Li) instead of (sigma_Li, eps_Li) (9 Dec 2026, before round 0)
Same force field (one per-atom LJ site, sigma_Li and eps_Li, geometric mixing); only the sampled coordinates change.
- r_lio = Li-O(carbonyl) distance where the mixed Li-O LJ equals +U = 2 kcal/mol (~3.4 kT) on the repulsive side,
  i.e. how close a carbonyl O can get before the LJ wall stops it. O = OCC (= OCD in fftool, 2.96 A / 0.21).
- Inversion (render_params.py): sigma_LiO = sqrt(sigma_Li sigma_O), eps_LiO = sqrt(eps_Li eps_O). With
  x = (sigma_LiO/r)^6, 4 eps_LiO (x^2 - x) = U gives x = (1 + sqrt(1 + U/eps_LiO))/2, so sigma_LiO = r x^(1/6) and
  sigma_Li = sigma_LiO^2 / sigma_O. Exact, one solution. sigma_Li is logged (params.inc.json, evals.csv).
- Why: published Li+ sets differ by 2x in sigma and ~3 decades in eps, but lie on one sigma-eps valley with nearly the
  same contact distance. A (sigma, eps) box wide enough to hold them all (sigma 1.35-2.95) is mostly unphysical
  corners; the (r_lio, eps) box holds them all and every point has a sensible contact.

| Li+ set (source checked 9 Dec) | sigma_Li | eps | log10 eps | r_lio |
|---|---|---|---|---|
| Aqvist / CL&P = OPLS-AA opls_406 (GROMACS oplsaa.ff) | 2.126 | 0.0183 | -1.74 | 2.05 |
| Aqvist adapted, Amber ff99 (frcmod.ionsff99_tip3p) | 2.026 | 0.0183 | -1.74 | 2.00 |
| Dang 1992 (OPLS&Pol SI; Wang & Wu methods) | 1.506 | 0.165 | -0.78 | 1.85 |
| Joung-Cheatham 2008 TIP3P / TIP4P-Ew / SPC/E (frcmod.ionsjc_*) | 1.826 / 1.440 / 1.409 | 0.028 / 0.104 / 0.337 | -1.55 / -0.98 / -0.47 | 1.93 / 1.78 / 1.83 |
| Li/Merz 2015 12-6 HFE TIP3P / SPC/E / TIP4P-Ew (frcmod.ions1lm_126_*) | 2.258 / 2.242 / 2.184 | 0.0031 / 0.0027 / 0.0017 | -2.51 / -2.56 / -2.77 | 1.98 / 1.96 / 1.90 |
| Li/Merz 2015 12-6 IOD (frcmod.ions1lm_iod) | 2.343 | 0.0059 | -2.23 | 2.07 |
| Sengupta/Li/Merz 2021 OPC HFE / IOD (frcmod.ionslm_*_opc) | 2.213 / 2.325 | 0.0022 / 0.0052 | -2.67 / -2.28 | 1.93 / 2.05 |
| Jensen-Jorgensen 2006, TIP4P (secondary source only) | 2.864 | 0.0005 | -3.30 | 2.08 |
| ECCions81, scaled charge 0.81 (search snippet only) | 1.516 | 0.052 | -1.28 | 1.79 |
| OPLS-AA opls_404, old Li+ (GROMACS oplsaa.ff) | 1.260 | 6.25 | +0.80 | 1.84 |
| x* per-atom rewrite | 1.557 | 0.0183 | -1.74 | 1.75 |

Amber values converted from Rmin/2 (sigma = 2 Rmin/2 / 2^(1/6)); files from github.com/Amber-MD/AmberClassic
dat/leap/parm and gromacs share/top/oplsaa.ff. Jensen-Jorgensen and ECCions81 not checked against the original tables.
15 published sets (mostly water-fitted; the EC-fitted Soetens set not found yet): r_lio 1.78-2.08 although sigma spans 1.26-2.86 and eps 4 decades. x* (1.75) is below all of them
(the Li-O ~1.75 vs ~1.9 A concern, now a parameter). Bounds: r_lio 1.70-2.15, eps -3.4 to -0.4 cover every set except opls_404 (eps 6.25, an old water-fitted outlier; its
r_lio 1.84 is inside, only its eps is not).
### Contact distances: literature, and r_lio / r_lif vs the measured RDF peaks (9 Dec 2026)
| pair | value (A) | source |
|---|---|---|
| Li-O(EC) | 1.90 +- 0.01 | neutron (abstract only; check full paper) |
| Li-O(PC) / Li-O(DMC) | 2.04 / 2.08 | neutron, ~10 mol% LiPF6 |
| Li-F(PF6) | 2.03 +- 0.06 | neutron, LiPF6 in DMC (same study) |
| Li-O(carbonyl) | ~1.9; earlier classical + AIMD 1.7-2.0 | Ong et al., J. Phys. Chem. B 2015, 119, 1535 (PBE AIMD, EC) |

Measured here (first RDF peak, quadratic fit, 200 frames after the first 20%):
| run | r_lio | Li-O peak | r_lif | Li-F peak |
|---|---|---|---|---|
| CL&P q 1.0 / 0.8 / 0.7 (basic-scales) | 2.05 | 2.08 / 2.13 / 2.11 | 2.01 | 2.07 / 2.19 / 2.20 |
| x* r9_m3_s2 | 1.75 | 1.75 | 1.73 | 1.74 |
| old-BO Li-per-atom | 1.75 | 1.76 | 1.72 | 1.76 |
| old-BO salt-per-atom (sigma_fp 2.83) | 1.75 | 1.76 | 1.64 | 1.66 |
So the Li-O peak = r_lio + 0.00-0.08 and the Li-F peak = r_lif + 0.02-0.19: r_lio is a direct handle on the contact.
x* is ~0.15 A short of neutron Li-O(EC) and ~0.3 A short of neutron Li-F; CL&P matches.
- r_lio floor 1.70 (was 1.60): the simulated range in Ong et al.; keeps x* (1.75) inside so the test still asks whether
  per-atom reaches x*'s fit.
- Li-F not reparameterised: sampling r_lif independently of r_lio makes the derived sigma_FP run 2.0-5.7 A at the box
  corners (sigma_FP also sizes F against solvent and F). With sigma_fp 2.7-3.45 the Li-F contact already follows Li-O
  (r_lif = r_lio -0.15..+0.1). r_lif is logged in params.inc.json and on the render "# mixed" line as a diagnostic.
- Contact distances (Li-O, Li-F peaks) enter the objective after the test (planned flow change), not now.
- Expect r_lio to carry the structure (CN, f_EC, density) and a long, flat GP length scale along eps: eps is not fixed
  by structure and is pinned once transport/residence enters the objective. Worth reporting.
- Caveats: U = 2 kcal/mol is a labelling choice (fixed in bo_config reparam.U_kcal; any 1-5 gives the same models).
  r_lio is the LJ wall only, not the Li-O RDF peak (wall + Coulomb, shifts with q_scale): report the peak separately.
  Li-F still follows from sigma_Li and sigma_fp (logged in params.inc.json). Box corners are extreme in sigma_Li
  (r 1.70 / eps 0.40 -> 1.21 A; r 2.15 / eps 0.0004 -> 3.11 A) but still have the stated contact.
- Checks (9 Dec): CL&P diagonal round-trips exactly (default render: r_lio 2.0473, sigma_Li 2.1260; 0-step E_vdwl
  1149.2601 = before); x* r_lio 1.7520 -> sigma_Li 1.5570, mixed Li-O 2.1469 (= x* 2.147); Dang, Jensen-Jorgensen,
  JC SPC/E recovered to 0.002 A; out-of-bound r_lio/eps refused; suggest.py emits --r-lio; pipeline on the old
  Li-per-atom dump (rendered as r_lio 1.752) reproduces theta 0.847, ingested with the new columns, hash e41a687a3b.

## Box size: search on 20-box, confirm on 60-box
The search runs on the 20-ion-pair box (`template-20box/`, ~3x cheaper per ns); the verdict is decided on the 60-box
(`template/`), so the final theta is computed exactly as in the old BO and compares directly with x*.
- 20-box references (x*, same data.lmp and 5 ns protocol, nonpolar-BO/pf6/finals/final-smallbox): theta 0.02 / 0.83 /
  2.22 over seeds 1-3, almost all from f_EC (0.703 / 0.732 / 0.750); density and CN terms small. 60-box x*: 0.03 / 0.02 /
  0.32. So 20-box theta is much noisier (and biased up by the noise); use it to steer, not to judge.
- Finalists: the 2-3 best by GP posterior mean (not lowest raw theta, which is often a lucky seed), preferring
  points with good neighbours.
- Confirm each on the 60-box from `template/`, in `confirm/` (not ingested into evals.csv: different fidelity); 2-3
  seeds for the best one, since x* itself spans 0.02-0.32 over seeds.
- 20-box runs are 10 ns NPT (decided 9 Dec, for less f_EC / CN PF6 noise): analysis skips 1 ns (last 9 ns, start-step
  500000 as before); volume for the rescale averaged over the last 8 ns. The 5 ns x* references above are therefore not
  directly comparable. No 10 ns x* reference (decided 9 Dec; verdict is on the 60-box only). Instead: 3 replicates of
  the per-atom x* point (q 0.86, r_lio 1.752, log eps -1.738, sigma_fp 3.12) in rep_s1-s3 (seeds 1-3), ingested as
  round 0, to measure 20-box noise near the optimum: f_EC SD well below ~2% -> 20-box search OK; ~3% or more -> search
  on the 60-box.
  60-box confirmation stays 5 ns (old protocol).
- GP noise: suggest.py fits y = log(1 + theta) with a learned WhiteKernel (bound 1e-4-1.0) and uses the posterior-mean
  incumbent. x* 20-box y = 0.02 / 0.60 / 1.17 (variance ~0.33), inside the bound, so no change needed.

## Success criterion (fixed 9 Dec)
theta < 1, judged on the 60-box confirmation runs. By construction of rev4 this means the targets are met jointly
(each term is 1 at its tolerance edge, and CN outside its window is penalised).

**Before calling it a fail, check the bounds.** If the best points sit on a bound (especially r_lio lo 1.70 or
either sigma_fp bound), it has not failed: widen that window and continue in this BO (extends the search, objective
unchanged). Only a fail with the optimum inside the bounds is a real fail.

## What comes next
- **Pass** -> per-atom model. Then improve the flow: contact distances (formalises the x* concern: Li-O ~1.75 A vs
  ~1.9 A first-principles), SSIP/CIP/AGG, transport, revised windows. That is a new objective: re-score x* under it from
  its existing trajectories (5 x 100 ns; analysis only) so the comparison stays fair. Then the cross-salt strategy.
- **Fail** -> step up the PLAN.md hierarchy one level at a time, with the improved flow: first s_anion (one
  anion-solvent sigma scale per salt); only if that is not enough, pair-specific Li-X terms. Each step is justified
  only by the previous one failing.

## Files
- template/: data.lmp, pair_diag.lmp (diagonals only), in.lmp (5 ns NPT, 2 fs), from tests/old-BO/Li-per-atom.
  60-box (9264 atoms); used for confirmation.
- template-20box/: data.lmp = the 20-pair packmol/fftool file of the x* small-box runs (git a3e9a70,
  final-smallbox/s1-s3, identical in all three; 3088 atoms, 33 A start, ~32.7 A after NPT); pair_diag.lmp identical
  to template/; in.lmp identical except 10 ns (run 5000000, ave/time 100 40000 5000000). Same type numbering, so the
  analysis selections are unchanged.
  Check (9 Dec): 0-step at CL&P
  with pair_diag + mixing vs the old full pair.lmp: E_vdwl 1149.260 vs 1149.255, Coulomb identical.
- scripts/: suggest.py, bo_objective.py, md_common.py unchanged from nonpolar-BO/scripts (suggest default --in-lmp
  pair_diag.lmp); render_params.py rewritten for per-atom (9 Dec: r_lio parameterisation, above); ingest.py / analyse_run.py only renamed
  parameter columns (sigma_li kept as a derived, logged column).
- Checks (8 Dec): baseline render = CL&P diagonals; 0-step energy with pair_diag + mixing vs old full pair.lmp:
  E_vdwl 1483.688 vs 1483.674 (fftool 6-dp rounding), Coulomb identical. render_params refuses a pair file with cross
  terms and out-of-bounds values. Pipeline test on the old Li-per-atom dump reproduces its theta 0.847.

## Process (per round; from this folder, P=~/md-project/.venv/bin/python)
Round 0 (9 Dec) is set up: rep_s1-s3 (per-atom x*, seeds 1-3) + r0_p1..p8 (Sobol, suggestions_r0.csv), rendered and
4 ps smoke-tested. Launch with `bash run_round0.sh here` (8 x 2 cores) / `bash run_round0.sh other` (r0_p6-p8).
1. Suggest points (round 0: 8 Sobol points; later rounds GP-EI once >= 8 evals):
   `$P scripts/suggest.py --salt pf6 --evals evals.csv --n 8 --seed 0`   -> suggestions_r<N>.csv/.json
2. For each point, make its folder and render the parameters:
   ```
   mkdir r0_p1 && cp template-20box/* r0_p1/ && cd r0_p1        # confirm/ runs: template/ instead
   $P ../scripts/render_params.py --config ../bo_config.json --salt pf6 --data data.lmp --in-lmp pair_diag.lmp \
       --q-scale ... --r-lio ... --eps-li-log10 ... --sigma-fp ...
   ```
3. Run: `OMP_NUM_THREADS=1 mpirun -np 16 --bind-to none ~/lammps/build/lmp -sf omp -pk omp 1 -in in.lmp`
4. Analyse (skip 1 ns: last 9 ns on the 20-box, last 4 ns on the 60-box; same command):
   (also prints Li-O(EC/DMC), Li-F and Li-P contact distances, and the Li-O peak offset from r_lio; stored in
   result.json "contacts", not in theta or evals.csv; scripts/contacts.py = analysis-scripts/contacts.py)
   ```
   $P ../scripts/analyse_run.py dump.lammpstrj --data data.eq.lmp --salt pf6 --config ../bo_config.json \
       --cation-sel "type 10" --anion-sel "type 8" --anion-coord-sel "type 9" --ec-sel "type 7" --dmc-sel "type 4" \
       --o-sel "type 2 or type 6" --start-step 500000 --params-json params.inc.json --label r0_p1 | tee analysis.txt
   ```
5. Log it: `cd .. && $P scripts/ingest.py r0_p1/result.json --round 0`  (append-only evals.csv; refuses cutoff
   fallbacks / drift unless --accept "reason")
6. When the round is in, go back to 1 (round number increments automatically).
