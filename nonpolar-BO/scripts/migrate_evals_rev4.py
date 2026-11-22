#!/usr/bin/env python3
"""
migrate_evals_rev4.py -- one-off for rev4: recompute the stored theta / t_* / objective_hash columns of evals.csv from the RAW
observables with the CURRENT bo_config.json (rev4 changed the cn_anion window).

Raw observables, parameters, labels and result_sha are never touched. suggest.py already re-scores on the
fly, so this only makes the stored columns (and ingest's hash check) consistent again.
The original is copied to <evals>.pre_<hash>.bak first (refuses if that backup already exists).

    python migrate_evals_rev4.py --salt pf6 --evals evals_pf6.csv --config bo_config.json
"""
import argparse, csv, os, shutil, sys
from bo_objective import load_objective, score, objective_hash

ap = argparse.ArgumentParser()
ap.add_argument("--salt", required=True); ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--evals", required=True)
a = ap.parse_args()

obj, _ = load_objective(a.config, a.salt)
h = objective_hash(obj)
raw = open(a.evals, newline="").read()
if raw and not raw.endswith("\n"): sys.exit(f"{a.evals} does not end in a newline -- fix that first (echo >> {a.evals})")
rows = list(csv.DictReader(raw.splitlines()))
cols = list(rows[0].keys())
need = ["theta", "t_density", "t_fec", "t_cn_ec", "t_cn_dmc", "t_cn_anion", "objective_hash"]
missing = [c for c in need if c not in cols]
if missing: sys.exit(f"{a.evals} lacks columns {missing}")
if all(r["objective_hash"] == h for r in rows if r["salt"] == a.salt):
    sys.exit(f"every {a.salt} row already has objective_hash {h}; nothing to do")

bak = f"{a.evals}.pre_{h}.bak"
if os.path.exists(bak): sys.exit(f"{bak} exists; refusing to overwrite a backup")
shutil.copy2(a.evals, bak)

print(f"{'id':>3} {'label':<11} {'cn_anion':>8} {'theta_old':>10} {'theta_new':>10}")
for r in rows:
    if r["salt"] != a.salt: continue
    old = float(r["theta"])
    sc = score(float(r["density"]), float(r["cn_ec"]), float(r["cn_dmc"]), obj, cn_anion=float(r["cn_anion"]))
    for k in need[:-1]: r[k] = sc[k]
    r["objective_hash"] = h
    print(f"{r['eval_id']:>3} {r['label']:<11} {float(r['cn_anion']):8.3f} {old:10.3f} {sc['theta']:10.3f}")

with open(a.evals, "w", newline="") as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
print(f"\nre-scored {a.evals} (backup {bak}); objective_hash now {h}")