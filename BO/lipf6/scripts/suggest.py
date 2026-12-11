#!/usr/bin/env python3
"""
suggest.py -- next batch of new points + promotion lists for the final LiPF6 BO (composite BO). You still run by hand.

    python scripts/suggest.py [--n 8] [--seed 0] [--explore]          (run from BO/lipf6)

Before acquisition.n_init_sobol points exist (or with --explore): scrambled Sobol points (round 0 = all n_init_sobol at once) over the init range
(--explore: the full lo/hi box; use once right after activating an escalation parameter).
Afterwards, composite BO:
  1. one GP per observable (Matern-5/2 ARD + fitted amplitude, inputs scaled to [0,1], outputs transformed: log D,
     logit fractions), trained on every point that has that observable, using its highest-stage value; each point's
     noise = that stage's simulation noise (bo_config). Pass-2 values therefore weigh more than pass-1 values.
  2. for each candidate, draw mc_samples joint samples (one per GP), back-transform, score with the targets
     (pass-2 tolerances) -> a distribution of theta.
  3. expected improvement on log(1 + theta) over the best predicted evaluated point; batch by kriging believer
     (each pick is added to every GP at its predicted mean before the next pick).
  Final-stage terms (ionicity, rho+) join only if acquisition.final_stage_in_acquisition is true and
  >= final_stage_min_points points have pass-3 data.
Promotions (printed and saved): to pass 2 = pass-1 points whose structure/pairing/contact terms each score <= 1;
to pass 3 = shortlist of the best pass-2 points (you choose 2-3).

Writes suggestions_r<N>.csv (new points: params, predicted theta, P(pass), worst predicted term) and
suggestions_r<N>.json (everything incl. GP length scales per observable = which parameters each observable depends on).
"""
import argparse, csv, json, os, sys, hashlib, warnings
from collections import defaultdict
import numpy as np
from scipy.stats import qmc
from sklearn.gaussian_process import GaussianProcessRegressor as GPR
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as Ck, WhiteKernel
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bo_common import (load, DEFAULT_CONFIG, param_box, STAGE_OBS, FINAL, STRUCTURE, spec_of, term, to_gp, from_gp,
                       gp_noise, best_values, score_point, passes)

ap = argparse.ArgumentParser()
ap.add_argument("--config", default=DEFAULT_CONFIG)
ap.add_argument("--evals", default=os.path.join(os.path.dirname(DEFAULT_CONFIG), "evals.csv"))
ap.add_argument("--n", type=int); ap.add_argument("--seed", type=int)
ap.add_argument("--explore", action="store_true"); ap.add_argument("--decimals", type=int, default=4)
ap.add_argument("--outdir", default=os.path.dirname(DEFAULT_CONFIG))
a = ap.parse_args()
C, P = load(a.config); AQ = P["acquisition"]
n_new = a.n or AQ["batch"]; seed = AQ["seed"] if a.seed is None else a.seed
names, lo, hi, ilo, ihi = param_box(P); D = len(names)
to_unit = lambda X: (X - lo) / (hi - lo); from_unit = lambda U: lo + U * (hi - lo)

rows = list(csv.DictReader(open(a.evals))) if os.path.exists(a.evals) else []
by_pt = defaultdict(list)
for r in rows: by_pt[r["point"]].append(r)
pts = sorted(by_pt, key=lambda p: min(int(r["eval_id"]) for r in by_pt[p]))
rnd = (max(int(r["round"]) for r in rows) + 1) if rows else 0
sha = hashlib.sha1(open(a.evals, "rb").read()).hexdigest()[:12] if rows else None
info = {"round": rnd, "seed": seed, "n": n_new, "evals_sha": sha, "n_points": len(pts), "params": names}
Xp = np.array([[float(by_pt[p][0][k]) if by_pt[p][0].get(k, "") != "" else 1.0 for k in names] for p in pts]) if pts else np.zeros((0, D))
best = {p: best_values(by_pt[p]) for p in pts}

# ---------------------------------------------------------------- observed status + promotions
obs_theta = {}
prom2, short3 = [], []
for p in pts:
    terms, th, missing = score_point(P, best[p], include_final=True)
    obs_theta[p] = (th, terms, missing)
    stages = {int(r["stage"]) for r in by_pt[p]}
    if max(stages) == 1 and all(terms.get(k, 99) <= 1.0 for k in STRUCTURE):
        prom2.append(p)
    if 2 in stages and 3 not in stages:
        t2 = sum(v for k, v in terms.items() if k not in FINAL); short3.append((t2, p))
short3 = [p for _, p in sorted(short3)[:5]]

# ---------------------------------------------------------------- new points
if len(pts) < AQ["n_init_sobol"] or a.explore:
    if not a.n and not a.explore: n_new = max(n_new, AQ["n_init_sobol"] - len(pts))   # round 0: one Sobol set of n_init_sobol
    s = qmc.Sobol(D, scramble=True, seed=seed + rnd)
    U = s.random_base2(int(np.log2(n_new))) if (n_new & (n_new - 1)) == 0 else s.random(n_new)
    X = (lo + U * (hi - lo)) if a.explore else (ilo + U * (ihi - ilo))
    info["mode"] = "sobol over full box (--explore)" if a.explore else f"sobol over init range ({len(pts)} points < {AQ['n_init_sobol']})"
    pred = [None] * len(X)
else:
    use_final = AQ["final_stage_in_acquisition"] and sum("ionicity" in best[p] for p in pts) >= AQ["final_stage_min_points"]
    gp_obs = STAGE_OBS[1] + (["ionicity", "rho_plus"] if use_final else [])
    Upts = to_unit(Xp)
    gps = {}
    for k in gp_obs:
        idx = [i for i, p in enumerate(pts) if k in best[p]]
        if len(idx) < 3: continue
        x = np.array([best[pts[i]][k][0] for i in idx]); st = [best[pts[i]][k][1] for i in idx]
        y = to_gp(k, x); nz = np.array([gp_noise(P, k, s_, xi) for s_, xi in zip(st, x)])
        ym, ys = y.mean(), (y.std() or 1.0)
        ker = Ck(1.0, (1e-2, 1e2)) * Matern([0.5] * D, (0.05, 20.0), nu=2.5) + WhiteKernel(1e-4, (1e-6, 1e-1))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            g = GPR(ker, alpha=(nz / ys) ** 2 + 1e-8, normalize_y=False, n_restarts_optimizer=8, random_state=seed).fit(Upts[idx], (y - ym) / ys)
        gps[k] = dict(gp=g, X=Upts[idx], y=(y - ym) / ys, alpha=(nz / ys) ** 2 + 1e-8, ym=ym, ys=ys,
                      ls=dict(zip(names, np.round(g.kernel_.k1.k2.length_scale, 3).tolist())))
    info["gp_length_scales"] = {k: v["ls"] for k, v in gps.items()}
    info["final_stage_in_acquisition"] = bool(use_final)
    rng = np.random.default_rng(seed + 1000 * rnd)
    S = AQ["mc_samples"]; Z = {k: rng.standard_normal(S) for k in gps}       # common random numbers across candidates

    def sample_theta(Uc):
        """theta samples (n_cand, S), P(pass), predicted term medians."""
        n = len(Uc); vals = {}
        for k, m in gps.items():
            mu, sd = m["gp"].predict(Uc, return_std=True)
            # sklearn's std includes the fitted WhiteKernel (a new noisy measurement); remove it -> spread of the true value
            sd = np.sqrt(np.maximum(sd ** 2 - m["gp"].kernel_.k2.noise_level, 0.0))
            z = (mu[:, None] + sd[:, None] * Z[k][None, :]) * m["ys"] + m["ym"]
            vals[k] = from_gp(k, z)
        tt = {k: term(spec_of(P, k), v, None) for k, v in vals.items()}
        th = sum(tt.values())
        ok = np.ones_like(th, bool)
        for v in tt.values(): ok &= v <= 1.0
        return th, ok.mean(1), {k: np.median(v, 1) for k, v in tt.items()}

    def refit_fixed(m, Xn, yn, an):
        f = GPR(m["gp"].kernel_, alpha=an, optimizer=None, normalize_y=False)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); f.fit(Xn, yn)
        m.update(gp=f, X=Xn, y=yn, alpha=an)

    cand = qmc.Sobol(D, scramble=True, seed=seed + 7 + rnd).random(AQ["candidates"])
    th_pts, _, _ = sample_theta(Upts)
    order = np.argsort(np.median(th_pts, 1))
    cand = np.vstack([cand] + [np.clip(Upts[i] + rng.normal(0, 0.05, (1024, D)), 0, 1) for i in order[:3]])
    best_log = np.min(np.mean(np.log1p(th_pts), 1)); info["incumbent"] = pts[order[0]]
    picks, pred, Uall = [], [], Upts.copy()
    for _ in range(n_new):
        ei = np.empty(len(cand)); pp = np.empty(len(cand)); med = np.empty(len(cand))
        for c0 in range(0, len(cand), 1024):
            th, okp, _ = sample_theta(cand[c0:c0 + 1024])
            ei[c0:c0 + 1024] = np.mean(np.maximum(best_log - np.log1p(th), 0), 1)
            pp[c0:c0 + 1024] = okp; med[c0:c0 + 1024] = np.median(th, 1)
        dmin = np.min(np.linalg.norm(cand[:, None, :] - Uall[None, :, :], axis=2), axis=1)
        ei[dmin < AQ["min_dist"]] = -1
        j = int(np.argmax(ei)); u = cand[j]
        _, _, tmed = sample_theta(u[None, :])
        worst = max(tmed, key=lambda k: tmed[k][0])
        pred.append(dict(theta_median=float(med[j]), p_pass=float(pp[j]), ei=float(ei[j]), worst=f"{worst} {tmed[worst][0]:.2f}"))
        picks.append(u); Uall = np.vstack([Uall, u])
        for k, m in gps.items():          # kriging believer: add the pick at its predicted mean to every GP
            mu = m["gp"].predict(u[None, :])
            refit_fixed(m, np.vstack([m["X"], u]), np.append(m["y"], mu), np.append(m["alpha"], 1e-6))
    X = from_unit(np.array(picks)); info["mode"] = "composite GP-EI (kriging believer)"

# ---------------------------------------------------------------- output
os.makedirs(a.outdir, exist_ok=True); out = os.path.join(a.outdir, f"suggestions_r{rnd}")
with open(out + ".csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["point"] + names + ["pred_theta_median", "p_pass", "worst_term"])
    for i, (x, pr) in enumerate(zip(X, pred), 1):
        w.writerow([f"r{rnd}_p{i}"] + [round(float(v), a.decimals) for v in x]
                   + ([f"{pr['theta_median']:.3f}", f"{pr['p_pass']:.3f}", pr["worst"]] if pr else ["", "", ""]))
info["points"] = [[round(float(v), a.decimals) for v in x] for x in X]; info["predictions"] = pred
info["promote_to_stage2"] = prom2; info["stage3_shortlist"] = short3
info["observed"] = {p: {"theta": round(obs_theta[p][0], 3), "pass": passes(obs_theta[p][1]),
                        "max_stage": max(int(r["stage"]) for r in by_pt[p])} for p in pts}
json.dump(info, open(out + ".json", "w"), indent=1)

print(f"\nround {rnd}: {info['mode']}; {len(pts)} points in evals\n")
for i, (x, pr) in enumerate(zip(X, pred), 1):
    print(f"  r{rnd}_p{i}  " + "  ".join(f"{k} {v:.{a.decimals}g}" for k, v in zip(names, x))
          + (f"   | theta~{pr['theta_median']:.2f}  P(pass) {pr['p_pass']:.2f}  worst {pr['worst']}" if pr else ""))
if "gp_length_scales" in info:
    print("\nGP length scales (short = observable depends strongly on that parameter):")
    for k, ls in info["gp_length_scales"].items(): print(f"  {k:18s} " + "  ".join(f"{n} {v:g}" for n, v in ls.items()))
print(f"\npromote to pass 2 (structure terms all <= 1, not yet run): {prom2 or 'none'}")
print(f"pass-3 shortlist (best pass-2 theta, pick 2-3): {short3 or 'none'}")
print(f"\nwrote {out}.csv / .json  ->  next: python scripts/setup_round.py {rnd}")
