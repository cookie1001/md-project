#!/usr/bin/env python3
"""
setup_round.py -- create run folders from suggest.py output, or promote existing points. Nothing is launched.

    python scripts/setup_round.py 3                      new points of suggestions_r3.csv -> r3_p1/ ... (pass 1, NPT)
    python scripts/setup_round.py --stage2 r2_p1 r2_p4   pass 2: <point>/NVT from templates/nvt (needs the pass-1 run done)
    python scripts/setup_round.py --stage3 r2_p4         pass 3: adds in_ext.lmp to <point>/NVT (needs pass 2 done)
(run from BO/lipf6). Each command prints the launch line (scripts/launch.sh). Existing folders/files are never overwritten.
"""
import argparse, csv, os, shutil, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bo_common import load, DEFAULT_CONFIG, param_names

ROOT = os.path.dirname(DEFAULT_CONFIG); TPL = os.path.join(ROOT, "templates"); SCR = os.path.join(ROOT, "scripts")
ap = argparse.ArgumentParser()
ap.add_argument("round", nargs="?", type=int)
ap.add_argument("--stage2", nargs="+", default=[]); ap.add_argument("--stage3", nargs="+", default=[])
a = ap.parse_args()
C, P = load(); names = param_names(P)
made = []

if a.round is not None:
    sug = os.path.join(ROOT, f"suggestions_r{a.round}.csv")
    if not os.path.exists(sug): sys.exit(f"no {sug}: run suggest.py first")
    for row in csv.DictReader(open(sug)):
        d = os.path.join(ROOT, row["point"])
        if os.path.exists(d): print(f"skip {row['point']}: folder exists"); continue
        os.makedirs(d)
        for f in ("in.lmp", "data.lmp", "pair_diag.lmp"): shutil.copy(os.path.join(TPL, "npt", f), d)
        args = sum(([f"--{k.replace('_', '-')}", row[k]] for k in names), [])
        r = subprocess.run([sys.executable, os.path.join(SCR, "render_params.py"), *args], cwd=d, capture_output=True, text=True)
        open(os.path.join(d, "render.txt"), "w").write(r.stdout + r.stderr)
        if r.returncode: sys.exit(f"render failed for {row['point']}:\n{r.stdout}{r.stderr}")
        made.append(row["point"]); print(f"made {row['point']}: " + "  ".join(f"{k} {row[k]}" for k in names))
    if made: print(f"\nlaunch (pass 1):  NP=4 bash scripts/launch.sh in.lmp " + " ".join(made))

for p in a.stage2:
    src = os.path.join(ROOT, p); d = os.path.join(src, "NVT")
    if not os.path.exists(os.path.join(src, "data.nvt_start.lmp")): print(f"skip {p}: no data.nvt_start.lmp (pass 1 not finished)"); continue
    if os.path.exists(d): print(f"skip {p}: NVT folder exists"); continue
    os.makedirs(d)
    for f in ("in.lmp", "viscosity.lmp"): shutil.copy(os.path.join(TPL, "nvt", f), d)   # viscosity.lmp is used by pass 3 (in_ext.lmp) in this folder
    for f in ("data.nvt_start.lmp", "pair_diag.lmp", "params.inc", "params.inc.json"): shutil.copy(os.path.join(src, f), d)
    made.append(f"{p}/NVT"); print(f"made {p}/NVT (pass 2, 20 ns NVT)")
if a.stage2 and made: print(f"\nlaunch (pass 2):  NP=4 bash scripts/launch.sh in.lmp " + " ".join(x for x in made if x.endswith("/NVT")))

ext = []
for p in a.stage3:
    d = os.path.join(ROOT, p, "NVT")
    if not os.path.exists(os.path.join(d, "restart.stage2_end.lmp")): print(f"skip {p}: no NVT/restart.stage2_end.lmp (pass 2 not finished)"); continue
    if os.path.exists(os.path.join(d, "in_ext.lmp")): print(f"skip {p}: in_ext.lmp exists"); continue
    shutil.copy(os.path.join(TPL, "nvt", "in_ext.lmp"), d); ext.append(f"{p}/NVT"); print(f"added {p}/NVT/in_ext.lmp (pass 3, to 100 ns)")
if ext: print(f"\nlaunch (pass 3):  NP=8 bash scripts/launch.sh in_ext.lmp " + " ".join(ext))
