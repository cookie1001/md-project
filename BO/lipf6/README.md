# Final LiPF6 BO (composite, staged)

Config: `bo_config.json` (targets, tolerances, stages, parameter box, acquisition). Theta is never stored: every script
re-scores the raw observables in `evals.csv` with the current config.

## One round
```
python scripts/suggest.py                         # -> suggestions_rN.csv/.json, promotion lists
python scripts/setup_round.py N                   # -> rN_p1 ... (renders params.inc from the suggestion)
NP=4 bash scripts/launch.sh in.lmp rN_p1 ...      # pass 1: 60-box, 5 ns NPT
cd rN_pK && python ../scripts/analyse_run.py --stage 1 --label rN_pK > analysis_stage1.txt
python scripts/ingest.py rN_pK/result_stage1.json --round N
python scripts/status.py
```
Promotion (suggest prints the lists):
```
python scripts/setup_round.py --stage2 rN_pK ...  # pass 2: <point>/NVT, 20 ns NVT from data.nvt_start.lmp
NP=4 bash scripts/launch.sh in.lmp rN_pK/NVT
cd rN_pK/NVT && python ../../scripts/analyse_run.py --stage 2 --label rN_pK > analysis_stage2.txt
python scripts/ingest.py rN_pK/NVT/result_stage2.json --round N

python scripts/setup_round.py --stage3 rN_pK      # pass 3: same NVT continued to 100 ns (restart; dump appended)
NP=8 bash scripts/launch.sh in_ext.lmp rN_pK/NVT
cd rN_pK/NVT && python ../../scripts/analyse_onsager.py --label rN_pK > analysis_stage3.txt
python scripts/ingest.py rN_pK/NVT/result_stage3.json --round N
```
Stage 4 (replicate 100 ns runs of the winner) is manual, outside these scripts.

Viscosity (recorded, not scored): pass 3 accumulates the Green-Kubo pressure-tensor autocorrelation on the fly,
one independent 500 ps correlation per 2 ns block (`templates/nvt/viscosity.lmp` -> `visc_gk_stage3.txt`, 40 blocks).
Off in pass 2 (+20% wall time for a +-20% eta). `analyse_onsager.py` reports eta +- SE by the Maginn
time-decomposition method (`scripts/gk.py`) and saves `visc_gk_stage3.png`: the running integral should flatten before the
marked cutoff and the fit should level off at the same value (a flag is printed otherwise). It also reports ionicity with
YH from the model's own eta (`ionicity_yh_eta_model`) next to the scored one (YH with expt eta 4.88 mPa s).

## Stages
| pass | run | measures | who gets it |
|---|---|---|---|
| 1 | 60-box 5 ns NPT | density, f_EC, CN, pairing, 4 x D, Li-O (f_EC-weighted), Li-F | every suggested point |
| 2 | 20 ns NVT | same minus density (lower D noise) | every pass-1 point with all structure terms <= 1 |
| 3 | NVT continued to 100 ns | ionicity (YH σ_NE), rho+ scored; σ (integer + scaled charge), t+ reported (onsager.py --yh-eta, barycentric, fit 1-5 ns) | 2-3 best pass-2 points, chosen by hand |

## How suggest works
One GP per observable (Matern-5/2 ARD, inputs in [0,1], log D / logit fractions), each point's highest-stage value with
that stage's simulation noise as its noise. Theta of a candidate = MC samples from all GPs scored with the pass-2
tolerances; acquisition = EI on log(1+theta); batch by kriging believer; candidates closer than `min_dist` (unit cube)
to an existing/picked point are excluded. First `n_init_sobol` points: Sobol in the init range.
Pass-3 terms join the acquisition only when `final_stage_in_acquisition` is true and >= 4 points have pass-3 data.

## Extending
- Escalation multiplier: set `active: true` in `pf6.escalation`, run `suggest.py --explore` once. Old points count as multiplier 1.
- New parameter: config entry + its mapping in `render_params.py`. Note `evals.csv` columns are fixed at creation (ingest refuses a different layout): add the column to evals.csv (blank/baseline for old rows) when you add a parameter.

## Files per point
`params.inc` / `params.inc.json` (rendered, do not hand-edit), `result_stage{1,2,3}.json` (raw observables, report-only
numbers, QC), `analysis_stage*.txt` (printout).
