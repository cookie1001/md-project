#!/usr/bin/env python3
"""
export_gp.py -- refit the BO surrogate exactly as suggest.py does (y = log(1+theta) from RAW observables with the
current bo_config.json, standardised; Matern-5/2 ARD + white noise; inputs scaled to [0,1]) and write CSVs for
plotting in R. Nothing here is used by the BO itself.

    python export_gp.py --salt pf6 --evals evals_pf6.csv --config bo_config.json --at r9_m3 \
        --pairs "q_scale:sigma_an_solv_scale" "q_scale:sigma_li_fp" "sigma_li_oec:sigma_li_odmc" --out gp_export

Writes into --out/:
  evals_scored.csv   every eval with theta recomputed under the current objective (theta_now) + the GP's own fit
  slices.csv         1-D slices through the --at point (other params held): param, x, mean, lo, hi (theta scale,
                     from mu +- 2 sd on the log scale), mu_log, sd_log
  grid_<a>__<b>.csv  2-D grids through the --at point: a, b, mean, sd_log
  gp_info.json       fitted kernel, length scales, the --at point, n evals
  with --full N:     full_profiles.csv (per parameter: min and mean predicted theta over ALL other parameters)
                     full_<a>__<b>.csv for every pair, N x N (min = best achievable, mean = average effect)
                     Hidden parameters are gridded by fitted length scale, so narrow optima are not missed.
Caveat for captions: every slice/grid is a cut through one point with the other parameters fixed.
"""
import argparse, csv, json, os, warnings
import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor as GPR
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel
from bo_objective import load_objective, score

ap = argparse.ArgumentParser()
ap.add_argument("--salt", required=True); ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--evals", default="evals.csv")
ap.add_argument("--at", default=None, help="label of the point to slice through (default: lowest theta)")
ap.add_argument("--pairs", nargs="*", default=["q_scale:sigma_an_solv_scale", "q_scale:sigma_li_fp"])
ap.add_argument("--n1", type=int, default=200, help="points per 1-D slice")
ap.add_argument("--n2", type=int, default=80, help="points per side of each 2-D grid")
ap.add_argument("--full", type=int, default=0,
                help="resolution N of the N x N pair maps for full-space projections (e.g. 40); 0 = skip")
ap.add_argument("--seed", type=int, default=0); ap.add_argument("--out", default="gp_export")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

obj, cfg = load_objective(a.config, a.salt)
P = cfg["params"]; names = ["q_scale"] + [k for k in P if k != "q_scale"]; D = len(names)
lo = np.array([P[k]["lo"] for k in names]); hi = np.array([P[k]["hi"] for k in names])
to_unit = lambda X: (X - lo) / (hi - lo)

rows = [r for r in csv.DictReader(open(a.evals)) if r["salt"] == a.salt]
X = np.array([[float(r[k]) for k in names] for r in rows])
th = np.array([score(float(r["density"]), float(r["cn_ec"]), float(r["cn_dmc"]), obj,
                     cn_anion=float(r["cn_anion"]))["theta"] for r in rows])
y = np.log1p(th); ym, ys = y.mean(), y.std() or 1.0

k = C(1.0, (1e-2, 1e2)) * Matern([0.4] * D, (0.05, 5.0), nu=2.5) + WhiteKernel(0.05, (1e-4, 1.0))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    gp = GPR(k, normalize_y=False, n_restarts_optimizer=15, random_state=a.seed).fit(to_unit(X), (y - ym) / ys)

def predict(Xq):
    mu, sd = gp.predict(to_unit(Xq), return_std=True)
    mu_log, sd_log = mu * ys + ym, sd * ys
    return mu_log, sd_log

def theta_band(mu_log, sd_log):
    return (np.expm1(mu_log), np.maximum(np.expm1(mu_log - 2 * sd_log), 0.0), np.expm1(mu_log + 2 * sd_log))

labels = [r["label"] for r in rows]
i0 = labels.index(a.at) if a.at else int(np.argmin(th))
x0 = X[i0]

# ---- evals with current-objective theta and the GP's in-sample fit
mu_in, sd_in = predict(X)
with open(f"{a.out}/evals_scored.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["eval_id", "round", "label"] + names + ["theta_now", "gp_mean", "gp_sd_log"])
    for r, xr, t, m, s in zip(rows, X, th, mu_in, sd_in):
        w.writerow([r["eval_id"], r["round"], r["label"]] + list(xr) + [t, np.expm1(m), s])

# ---- 1-D slices
with open(f"{a.out}/slices.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["param", "x", "mean", "lo", "hi", "mu_log", "sd_log"])
    for j, nm in enumerate(names):
        Xq = np.tile(x0, (a.n1, 1)); Xq[:, j] = np.linspace(lo[j], hi[j], a.n1)
        m, s = predict(Xq); mean, l, h = theta_band(m, s)
        for xv, *vals in zip(Xq[:, j], mean, l, h, m, s):
            w.writerow([nm, xv] + list(vals))

# ---- 2-D grids
for pair in a.pairs:
    pa, pb = pair.split(":"); ja, jb = names.index(pa), names.index(pb)
    ga, gb = np.linspace(lo[ja], hi[ja], a.n2), np.linspace(lo[jb], hi[jb], a.n2)
    A, B = np.meshgrid(ga, gb, indexing="ij")
    Xq = np.tile(x0, (A.size, 1)); Xq[:, ja] = A.ravel(); Xq[:, jb] = B.ravel()
    m, s = predict(Xq)
    with open(f"{a.out}/grid_{pa}__{pb}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow([pa, pb, "mean", "sd_log"])
        for av, bv, mv, sv in zip(A.ravel(), B.ravel(), np.expm1(m), s):
            w.writerow([av, bv, mv, sv])

# ---- projections over the FULL space: for each parameter / pair, predicted theta minimised (best achievable when
# the other parameters are free) and averaged (average effect) over all other parameters. The hidden parameters are
# gridded at a resolution set by the fitted length scales (~3 points per length scale), because a uniform coarse grid
# misses narrow optima (e.g. the Li-O sizes, whose length scale is ~0.07 of their range). Mean prediction only.
if a.full:
    ls_u = np.atleast_1d(gp.kernel_.k1.k2.length_scale)
    n_hidden = [int(np.clip(np.ceil(3.0 / l) + 1, 5, 40)) for l in ls_u]
    def project(plot_dims, n_plot):
        hid = [k for k in range(D) if k not in plot_dims]
        Hg = np.stack(np.meshgrid(*[np.linspace(0, 1, n_hidden[k]) for k in hid], indexing="ij"), -1).reshape(-1, len(hid))
        Pg = np.stack(np.meshgrid(*[np.linspace(0, 1, n_plot) for _ in plot_dims], indexing="ij"), -1).reshape(-1, len(plot_dims))
        h = len(Hg); bp = max(1, 400000 // h); mins, means = [], []
        for b0 in range(0, len(Pg), bp):
            P = Pg[b0:b0 + bp]
            U = np.empty((len(P) * h, D))
            for c, k in enumerate(plot_dims): U[:, k] = np.repeat(P[:, c], h)
            for c, k in enumerate(hid): U[:, k] = np.tile(Hg[:, c], len(P))
            T = np.expm1(gp.predict(U) * ys + ym).reshape(len(P), h)
            mins.append(T.min(1)); means.append(T.mean(1))
        X = lo[list(plot_dims)] + Pg * (hi - lo)[list(plot_dims)]
        return X, np.concatenate(mins), np.concatenate(means)
    with open(f"{a.out}/full_profiles.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["param", "x", "min_theta", "mean_theta"])
        for j, nm in enumerate(names):
            X, mn, me = project((j,), 60)
            for xv, a1, a2 in zip(X[:, 0], mn, me): w.writerow([nm, xv, a1, a2])
    for i in range(D):
        for j in range(i + 1, D):
            X, mn, me = project((i, j), a.full)
            with open(f"{a.out}/full_{names[i]}__{names[j]}.csv", "w", newline="") as f:
                w = csv.writer(f); w.writerow([names[i], names[j], "min_theta", "mean_theta"])
                for (xa, xb), a1, a2 in zip(X, mn, me): w.writerow([xa, xb, a1, a2])
    print("full-space projections: hidden-grid points per parameter " + str(dict(zip(names, n_hidden)))
          + f"; pairs at {a.full}x{a.full}; wrote full_profiles.csv + {D*(D-1)//2} full_<a>__<b>.csv")

ls = gp.kernel_.k1.k2.length_scale
json.dump({"kernel": str(gp.kernel_), "length_scales_unit": dict(zip(names, map(float, ls))),
           "at_label": labels[i0], "at_point": dict(zip(names, map(float, x0))), "at_theta": float(th[i0]),
           "n_evals": len(rows), "objective_note": "theta recomputed from raw observables with the current config"},
          open(f"{a.out}/gp_info.json", "w"), indent=1)
print(f"fitted on {len(rows)} evals; slicing through {labels[i0]} (theta {th[i0]:.3f})")
print("kernel:", gp.kernel_)
print(f"wrote {a.out}/: evals_scored.csv, slices.csv, " + ", ".join(f"grid_{p.replace(':', '__')}.csv" for p in a.pairs) + ", gp_info.json")