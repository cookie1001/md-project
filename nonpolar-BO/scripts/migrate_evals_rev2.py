#!/usr/bin/env python3
"""
migrate_evals_rev2.py -- one-off: bring a rev1 evals.csv to the rev2 layout.

  * adds sigma_li_fp (every rev1 run used the geometric Li-FP sigma; pass it explicitly)
  * adds t_cn_anion and recomputes theta + all t_* columns with the CURRENT bo_config.json
  * sets objective_hash to the current objective
  * keeps every raw observable, result_sha, label etc. unchanged
The original is copied to <evals>.rev1.bak first (refuses if that backup already exists).

    python migrate_evals_rev2.py --salt pf6 --evals evals_pf6.csv --sigma-li-fp 2.575484
"""
import argparse, csv, os, shutil, sys
from bo_objective import load_objective, score, objective_hash

ap = argparse.ArgumentParser()
ap.add_argument("--salt", required=True); ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--evals", required=True)
ap.add_argument("--sigma-li-fp", type=float, required=True, help="the geometric Li-FP sigma the rev1 runs used")
a = ap.parse_args()

obj, cfg = load_objective(a.config, a.salt)
P = cfg["params"]["sigma_li_fp"]
if not P["lo"] <= a.sigma_li_fp <= P["hi"]: sys.exit(f"--sigma-li-fp {a.sigma_li_fp} outside config bounds")

rows = list(csv.DictReader(open(a.evals)))
old_cols = list(rows[0].keys())
if "sigma_li_fp" in old_cols: sys.exit(f"{a.evals} already has sigma_li_fp -- already migrated?")
bak = a.evals + ".rev1.bak"
if os.path.exists(bak): sys.exit(f"{bak} exists; refusing to overwrite a backup")
shutil.copy2(a.evals, bak)

cols = []
for c in old_cols:
    cols.append(c)
    if c == "sigma_li_odmc": cols.append("sigma_li_fp")
    if c == "t_cn_dmc": cols.append("t_cn_anion")

h = objective_hash(obj)
print(f"{'id':>3} {'label':<8} {'q':>6} {'cn_an':>6} {'theta_rev1':>11} {'theta_rev2':>11} {'t_cn_anion':>10}")
for r in rows:
    if r["salt"] != a.salt: continue
    old = float(r["theta"])
    sc = score(float(r["density"]), float(r["cn_ec"]), float(r["cn_dmc"]), obj, cn_anion=float(r["cn_anion"]))
    r["sigma_li_fp"] = a.sigma_li_fp
    for k in ("theta", "t_density", "t_fec", "t_cn_ec", "t_cn_dmc", "t_cn_anion"): r[k] = sc[k]
    r["objective_hash"] = h
    print(f"{r['eval_id']:>3} {r['label']:<8} {float(r['q_scale']):6.3f} {float(r['cn_anion']):6.3f} "
          f"{old:11.3f} {sc['theta']:11.3f} {sc['t_cn_anion']:10.3f}")

with open(a.evals, "w", newline="") as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
print(f"\nmigrated {a.evals} (backup {bak}); objective_hash now {h}")
