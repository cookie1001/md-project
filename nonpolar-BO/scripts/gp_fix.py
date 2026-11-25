#!/usr/bin/env python3
"""
gp_fix.py -- refit the BO surrogate exactly as suggest.py / export_gp.py do, then find the parameters that minimise
the GP mean with some parameters FIXED (e.g. q_scale = 0.78). Prints the best point, its predicted theta band, and
a render_params.py command.

    python gp_fix.py --salt pf6 --evals evals_pf6.csv --config bo_config.json --fix q_scale=0.78
"""
import argparse, csv, warnings
import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc
from sklearn.gaussian_process import GaussianProcessRegressor as GPR
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel
from bo_objective import load_objective, score

ap = argparse.ArgumentParser()
ap.add_argument("--salt", required=True); ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--evals", default="evals.csv")
ap.add_argument("--fix", nargs="+", required=True, help="name=value pairs, e.g. q_scale=0.78")
ap.add_argument("--starts", type=int, default=256); ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--decimals", type=int, default=3)
a = ap.parse_args()

obj, cfg = load_objective(a.config, a.salt)
P = cfg["params"]; names = ["q_scale"] + [k for k in P if k != "q_scale"]; D = len(names)
lo = np.array([P[k]["lo"] for k in names]); hi = np.array([P[k]["hi"] for k in names])
to_unit = lambda X: (X - lo) / (hi - lo)

fixed = {}
for s in a.fix:
    k, v = s.split("="); assert k in names, f"unknown parameter {k}"
    v = float(v); j = names.index(k)
    assert lo[j] <= v <= hi[j], f"{k}={v} outside [{lo[j]}, {hi[j]}]"
    fixed[j] = v
free = [j for j in range(D) if j not in fixed]

rows = [r for r in csv.DictReader(open(a.evals)) if r["salt"] == a.salt]
X = np.array([[float(r[k]) for k in names] for r in rows])
th = np.array([score(float(r["density"]), float(r["cn_ec"]), float(r["cn_dmc"]), obj,
                     cn_anion=float(r["cn_anion"]))["theta"] for r in rows])
y = np.log1p(th); ym, ys = y.mean(), y.std() or 1.0
k = C(1.0, (1e-2, 1e2)) * Matern([0.4] * D, (0.05, 5.0), nu=2.5) + WhiteKernel(0.05, (1e-4, 1.0))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    gp = GPR(k, normalize_y=False, n_restarts_optimizer=15, random_state=a.seed).fit(to_unit(X), (y - ym) / ys)

def full(z):                       # z = free params in unit cube -> full unit vector
    u = np.empty(D); u[free] = z
    for j, v in fixed.items(): u[j] = (v - lo[j]) / (hi[j] - lo[j])
    return u
def f(z):
    return float(gp.predict(full(z)[None, :])[0])

Z0 = qmc.Sobol(len(free), seed=a.seed).random(a.starts)
vals = gp.predict(np.array([full(z) for z in Z0]))
best = None
for z in Z0[np.argsort(vals)[:20]]:          # polish the 20 best Sobol points
    r = minimize(f, z, method="L-BFGS-B", bounds=[(0, 1)] * len(free))
    if best is None or r.fun < best.fun: best = r
u = full(best.x); x = lo + u * (hi - lo)
xr = np.round(x, a.decimals)
mu, sd = gp.predict(to_unit(xr)[None, :], return_std=True)
mu_log, sd_log = mu[0] * ys + ym, sd[0] * ys

print(f"GP: {gp.kernel_}")
print(f"fixed: " + ", ".join(f"{names[j]}={v}" for j, v in fixed.items()))
print(f"{'param':22s} {'best':>8s}   bounds")
for j, nm in enumerate(names):
    tag = "  (fixed)" if j in fixed else ("  <- at bound" if u[j] < 0.01 or u[j] > 0.99 else "")
    print(f"{nm:22s} {xr[j]:8.{a.decimals}f}   [{lo[j]}, {hi[j]}]{tag}")
print(f"predicted theta (rounded point): {np.expm1(mu_log):.3f}  "
      f"[{max(np.expm1(mu_log - 2 * sd_log), 0):.3f}, {np.expm1(mu_log + 2 * sd_log):.3f}]  (mean, +-2 sd)")
i_best = int(np.argmin(th))
print(f"best observed: {rows[i_best]['label']} theta={th[i_best]:.3f}")
flag = {n: "--" + n.replace("_", "-") for n in names}
print("\nrender flags:\n  " + " ".join(f"{flag[n]} {xr[j]:.{a.decimals}f}" for j, n in enumerate(names)))