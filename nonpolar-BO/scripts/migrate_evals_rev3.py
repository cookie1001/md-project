#!/usr/bin/env python3
"""
migrate_add_param.py -- one-off: add a new parameter column to evals.csv, set to the value every
earlier run actually used, in the column position ingest.py expects. Nothing else changes (the
objective is untouched, so theta, t_* and objective_hash stay as they are).
The original is copied to <evals>.pre_<param>.bak first (refuses if that backup already exists).

    python migrate_add_param.py --evals evals_pf6.csv --param sigma_an_solv_scale --value 1.0 --after sigma_li_fp
"""
import argparse, csv, os, shutil, sys

ap = argparse.ArgumentParser()
ap.add_argument("--evals", required=True)
ap.add_argument("--param", required=True); ap.add_argument("--value", required=True)
ap.add_argument("--after", required=True, help="existing column the new one goes after (match ingest.py COLS)")
a = ap.parse_args()

rows = list(csv.DictReader(open(a.evals)))
cols = list(rows[0].keys())
if a.param in cols: sys.exit(f"{a.evals} already has {a.param}")
if a.after not in cols: sys.exit(f"{a.evals} has no column {a.after}")
bak = f"{a.evals}.pre_{a.param}.bak"
if os.path.exists(bak): sys.exit(f"{bak} exists; refusing to overwrite a backup")
shutil.copy2(a.evals, bak)

i = cols.index(a.after) + 1
cols = cols[:i] + [a.param] + cols[i:]
for r in rows: r[a.param] = a.value
with open(a.evals, "w", newline="") as f:
    w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
print(f"added {a.param} = {a.value} to {len(rows)} rows of {a.evals} (backup {bak})")