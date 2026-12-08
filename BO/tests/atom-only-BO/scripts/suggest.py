#!/usr/bin/env python3
"""
suggest.py -- propose the next batch of parameter points for the BO (you still run them by hand).

  round 0 (evals.csv empty/absent, or fewer than --min-train rows): scrambled Sobol points
  over the init_lo/init_hi range in bo_config.json (falls back to lo/hi) (+ optionally the baseline point with --baseline).
  later rounds: GP surrogate on y = log(1 + theta) (Matern-5/2 ARD + learned white noise, inputs
  scaled to [0,1]), batch chosen by Expected Improvement with kriging-believer fantasies.
  theta is RECOMPUTED from the raw observables in evals.csv using the current config.

    python suggest.py --salt pf6 --evals evals.csv --n 6 [--seed 0] [--decimals 3] [--baseline] [--explore]

--explore (rev2): force a Sobol round over the FULL lo/hi box even with enough data. Use it once right
after adding a parameter: every earlier row sits at one value of the new parameter, so the GP cannot
learn a length scale along it and EI may never look there.
Parameters are every key of bo_config params (q_scale first), so adding one needs no code change here.

Writes suggestions_r<N>.csv/.json (hyperparameters, seed, evals.csv hash: reproducible) and prints
the exact render_params.py command per point. Runs with accepted-but-flagged rows are included.
"""
import argparse, csv, json, os, hashlib, warnings
import numpy as np
from scipy.stats import norm, qmc
from sklearn.gaussian_process import GaussianProcessRegressor as GPR
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel
from bo_objective import load_objective, score

ap = argparse.ArgumentParser()
ap.add_argument("--salt", required=True); ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--evals", default="evals.csv"); ap.add_argument("--n", type=int, default=6)
ap.add_argument("--seed", type=int, default=0); ap.add_argument("--decimals", type=int, default=3)
ap.add_argument("--min-train", type=int, default=8, help="below this many evals, do a Sobol round")
ap.add_argument("--baseline", action="store_true", help="round 0 only: include q=1, geometric sigma as point 1")
ap.add_argument("--min-dist", type=float, default=0.08,
                help="min distance (unit-cube) between a new pick and any run/picked point (was hard-coded 0.03)")
ap.add_argument("--explore", action="store_true", help="force a Sobol round over the full lo/hi box (after adding a parameter)")
ap.add_argument("--data", default="data.lmp"); ap.add_argument("--in-lmp", default="pair_diag.lmp")
a = ap.parse_args()

obj, cfg = load_objective(a.config, a.salt)
P = cfg["params"]; names = ["q_scale"] + [k for k in P if k != "q_scale"]; D = len(names)
sig_names = names[1:]
lo = np.array([P[k]["lo"] for k in names]); hi = np.array([P[k]["hi"] for k in names])
ilo = np.array([P[k].get("init_lo", P[k]["lo"]) for k in names]); ihi = np.array([P[k].get("init_hi", P[k]["hi"]) for k in names])
to_unit = lambda X: (X - lo) / (hi - lo); from_unit = lambda U: lo + U * (hi - lo)

rows = list(csv.DictReader(open(a.evals))) if os.path.exists(a.evals) else []
rows = [r for r in rows if r["salt"] == a.salt]
rnd = (max(int(r["round"]) for r in rows) + 1) if rows else 0
sha = hashlib.sha1(open(a.evals, "rb").read()).hexdigest()[:12] if os.path.exists(a.evals) else None
info = {"salt": a.salt, "round": rnd, "seed": a.seed, "n": a.n, "evals_sha": sha, "n_train": len(rows), "min_dist": a.min_dist}

missing = [k for k in names if rows and k not in rows[0]]
if missing: raise SystemExit(f"{a.evals} lacks columns {missing}; run migrate_add_param.py first")

if len(rows) < a.min_train or a.explore:
    s = qmc.Sobol(D, scramble=True, seed=a.seed + rnd)
    U = s.random_base2(int(np.log2(a.n))) if (a.n & (a.n - 1)) == 0 else s.random(a.n)
    if a.explore:
        X = lo + U * (hi - lo); info["mode"] = "sobol over full box (--explore)"
    else:
        X = ilo + U * (ihi - ilo); info["mode"] = f"sobol (only {len(rows)} evals < min-train {a.min_train})"
    if a.baseline and rnd == 0:
        X = np.vstack([[cfg["q_ref"]] + [np.nan] * (D - 1), X[: a.n - 1]]); info["baseline_first"] = True
    pred = [None] * len(X)
else:
    Xo = np.array([[float(r[k]) for k in names] for r in rows])
    th = np.array([score(float(r["density"]), float(r["cn_ec"]), float(r["cn_dmc"]), obj,
                         cn_anion=float(r["cn_anion"]))["theta"] for r in rows])
    y = np.log1p(th); ym, ys = y.mean(), y.std() or 1.0
    k = C(1.0, (1e-2, 1e2)) * Matern([0.4] * D, (0.05, 5.0), nu=2.5) + WhiteKernel(0.05, (1e-4, 1.0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gp = GPR(k, normalize_y=False, n_restarts_optimizer=15, random_state=a.seed).fit(to_unit(Xo), (y - ym) / ys)
    info["kernel"] = str(gp.kernel_); info["best_theta_observed"] = float(th.min())
    rng = np.random.default_rng(a.seed + 1000 * rnd)
    cand = qmc.Sobol(D, scramble=True, seed=a.seed + 7).random(2 ** 14)
    top = to_unit(Xo[np.argsort(th)[:3]])
    cand = np.vstack([cand] + [np.clip(t + rng.normal(0, 0.05, (1500, D)), 0, 1) for t in top])
    Ut, yt = to_unit(Xo), (y - ym) / ys
    fixed = GPR(gp.kernel_, optimizer=None, normalize_y=False)
    picks, pred = [], []
    for _ in range(a.n):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fixed.fit(Ut, yt)
            mu_t = fixed.predict(Ut); best = mu_t.min()          # noise-robust incumbent
            mu, sd = fixed.predict(cand, return_std=True)
        sd = np.maximum(sd, 1e-9); z = (best - mu) / sd
        ei = (best - mu) * norm.cdf(z) + sd * norm.pdf(z)
        # skip candidates too close to a point already run / picked
        d = np.min(np.linalg.norm(cand[:, None, :] - Ut[None, :, :], axis=2), axis=1)
        ei[d < a.min_dist] = -1
        j = int(np.argmax(ei)); picks.append(cand[j])
        pred.append((float(np.expm1(mu[j] * ys + ym)), float(sd[j] * ys)))
        Ut = np.vstack([Ut, cand[j]]); yt = np.append(yt, mu[j])  # kriging believer
    X = from_unit(np.array(picks)); info["mode"] = "GP-EI (kriging believer)"

geo = "geometric"
out = f"suggestions_r{rnd}"
with open(out + ".csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["point"] + names + ["pred_theta", "pred_sd_log1p"])
    print(f"\nround {rnd}: {info['mode']}; {len(rows)} evals used\n")
    for i, x in enumerate(X, 1):
        xr = [None if np.isnan(v) else round(float(v), a.decimals) for v in x]
        pt = pred[i - 1]
        w.writerow([i] + xr + ([f"{pt[0]:.3f}", f"{pt[1]:.3f}"] if pt else ["", ""]))
        cmd = f"python render_params.py --salt {a.salt} --data {a.data} --in-lmp {a.in_lmp} --q-scale {xr[0]}"
        cmd += "".join(f" --{k.replace('_', '-')} {v}" for k, v in zip(sig_names, xr[1:]) if v is not None)
        print(f"[{i}] q {xr[0]}  " + "  ".join(f"{k} {geo if v is None else v}" for k, v in zip(sig_names, xr[1:]))
              + (f"   pred theta {pt[0]:.2f} (log1p sd {pt[1]:.2f})" if pt else ""))
        print("    " + cmd)
info["points"] = [[None if np.isnan(v) else round(float(v), a.decimals) for v in x] for x in X]
json.dump(info, open(out + ".json", "w"), indent=1)
print(f"\nwrote {out}.csv/.json")