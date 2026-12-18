#!/usr/bin/env python3
"""Rewrite the P and F charges in params.inc (+ .json) made by render_params.py with a P-F charge split factor s:
    q_X = q_scale * ( -1/7 + s * (q_X,CL&P + 1/7) )      X = P, F
s = 1 is CL&P (P +1.34, F -0.39); s = 0 spreads the charge evenly (-1/7 each). The total stays -q_scale for any s.
    python apply_split.py 0.9        (run inside the point folder, after render_params.py; once only)"""
import json, re, sys
s = float(sys.argv[1]); j = json.load(open("params.inc.json")); inc = open("params.inc").read()
if "charge_split" in j: sys.exit("split already applied")
q = j["q_scale"]; new = {n: q * (-1 / 7 + s * (b + 1 / 7)) for n, b in (("P", 1.34), ("FP", -0.39))}
if abs(new["P"] + 6 * new["FP"] + q) > 1e-9: sys.exit("anion charge changed")
for n, v in new.items():
    inc, k = re.subn(rf"(set type \d+ charge )\S+(   # {n}  .*)", rf"\g<1>{v:.8f}\g<2>  split x{s:g}", inc)
    if k != 1: sys.exit(f"{n} charge line not found")
    j["charges"][n] = v
j["charge_split"] = s
open("params.inc", "w").write(inc); json.dump(j, open("params.inc.json", "w"), indent=1); print(inc)
