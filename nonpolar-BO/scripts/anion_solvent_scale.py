#!/usr/bin/env python3
"""
anion_solvent_scale.py -- one-off TEST helper (not yet part of the BO): append pair_coeff overrides that
scale sigma for every <anion contact atom>-<solvent atom> pair by one factor, epsilon kept geometric.

"Solvent" = every type in data.lmp Masses except the ones in --exclude (the ions). Run it AFTER
render_params.py in the same folder; it appends to params.inc (which in.lmp includes after the
diagonal block, so these lines override fftool's mixed cross terms).

    python $S/render_params.py ... --q-scale 0.75 --sigma-li-oec .. --sigma-li-odmc .. --sigma-li-fp ..
    python $S/anion_solvent_scale.py --data data.lmp --in-lmp pair.lmp --scale 0.95
"""
import argparse, math, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("--data", required=True); ap.add_argument("--in-lmp", required=True)
ap.add_argument("--scale", type=float, required=True, help="multiplier on geometric FP-solvent sigma")
ap.add_argument("--contact", default="FP", help="anion contact atom type name")
ap.add_argument("--exclude", nargs="+", default=["Li", "P", "FP"], help="ion type names (not solvent)")
ap.add_argument("--out", default="params.inc")
a = ap.parse_args()

L = [l.rstrip() for l in open(a.data)]
j = L.index("Masses") + 2; name2id = {}
while L[j].strip():
    p = L[j].split("#"); name2id[p[1].split()[0]] = int(p[0].split()[0]); j += 1
rx = re.compile(r"^\s*pair_coeff\s+(\d+)\s+(\d+)\s+(?:[A-Za-z][\w/]*\s+)?([-\d.eE+]+)\s+([-\d.eE+]+)")
diag = {}
for l in open(a.in_lmp):
    m = rx.match(l)
    if m and m.group(1) == m.group(2) and not l.lstrip().startswith("#"):
        diag[int(m.group(1))] = (float(m.group(3)), float(m.group(4)))
if a.contact not in name2id: sys.exit(f"{a.contact} not in data.lmp Masses ({sorted(name2id)})")
for nm in a.exclude:
    if nm not in name2id: sys.exit(f"--exclude name {nm} not in data.lmp Masses")
f = name2id[a.contact]
solv = sorted(t for nm, t in name2id.items() if nm not in a.exclude)
id2name = {t: nm for nm, t in name2id.items()}

out = [f"# anion_solvent_scale.py: {a.contact}-solvent sigma x {a.scale} (eps geometric) -- TEST"]
for t in solv:
    e = math.sqrt(diag[f][0] * diag[t][0]); g = math.sqrt(diag[f][1] * diag[t][1])
    i, k = sorted((f, t))
    out.append(f"pair_coeff {i} {k} {e:.8f} {g * a.scale:.6f}   # {a.contact}-{id2name[t]}  (geometric sigma {g:.6f})")
open(a.out, "a").write("\n".join(out) + "\n")
print("\n".join(out)); print(f"# appended {len(solv)} lines to {a.out}")