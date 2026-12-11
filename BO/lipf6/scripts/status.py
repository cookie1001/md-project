#!/usr/bin/env python3
"""
status.py -- every point in evals.csv: highest stage, theta, pass (every term <= 1), each term, worst term.
Scored from the raw observables with the CURRENT bo_config (highest-stage value of each observable, that stage's tolerance).

    python scripts/status.py [--sort theta|point] [--csv status.csv]
"""
import argparse, csv, os, sys
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bo_common import load, DEFAULT_CONFIG, ALL_OBS, best_values, score_point, passes, param_names

ap = argparse.ArgumentParser()
ap.add_argument("--evals", default=os.path.join(os.path.dirname(DEFAULT_CONFIG), "evals.csv"))
ap.add_argument("--sort", default="theta"); ap.add_argument("--csv")
a = ap.parse_args()
C, P = load(); names = param_names(P)
by = defaultdict(list)
for r in csv.DictReader(open(a.evals)): by[r["point"]].append(r)
out = []
for p, rs in by.items():
    b = best_values(rs); terms, th, missing = score_point(P, b)
    out.append(dict(point=p, stage=max(int(r["stage"]) for r in rs), theta=th, ok=passes(terms) and not missing,
                    worst=max(terms, key=terms.get) if terms else "", terms=terms, params={k: rs[0][k] for k in names}))
out.sort(key=(lambda o: o["theta"]) if a.sort == "theta" else (lambda o: o["point"]))
short = {"density": "rho", "f_ec": "fEC", "cn_solvent_total": "CNtot", "ion_pairing": "pair", "D_li": "DLi", "D_pf6": "DPF6",
         "D_ec": "DEC", "D_dmc": "DDMC", "r_li_o": "LiO", "r_li_f": "LiF",
         "ionicity": "ion", "rho_plus": "rho+"}
print(f"{'point':10s} st {'theta':>7s} pass  " + " ".join(f"{short[k]:>6s}" for k in ALL_OBS) + "  worst")
for o in out:
    print(f"{o['point']:10s} {o['stage']:2d} {o['theta']:7.2f} {'yes ' if o['ok'] else 'no  '} "
          + " ".join(f"{o['terms'][k]:6.2f}" if k in o["terms"] else f"{'-':>6s}" for k in ALL_OBS) + f"  {o['worst']}")
print("terms = penalties (1 = one combined uncertainty / window weight); '-' = not measured yet. pass = every scored term <= 1")
if a.csv:
    with open(a.csv, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["point", "stage", "theta", "pass", "worst"] + names + ALL_OBS)
        for o in out: w.writerow([o["point"], o["stage"], f"{o['theta']:.4f}", o["ok"], o["worst"]] + [o["params"][k] for k in names]
                                 + [f"{o['terms'][k]:.4f}" if k in o["terms"] else "" for k in ALL_OBS])
