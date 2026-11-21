#!/usr/bin/env python3
"""
render_params.py -- write the LAMMPS include file (params.inc) for one BO evaluation.

in.lmp never changes; it just does `include params.inc` after the diagonal pair_coeff
block. This script reads data.lmp (type names from Masses comments, charges and counts
from Atoms) and in.lmp (diagonal eps/sigma) and emits:

    set type <N> charge <q*scale>     for each name in types.scale_charge
    pair_coeff <i> <j> <eps_geo> <sigma>   for Li-<EC carbonyl O>, Li-<DMC carbonyl O>
                                           and Li-<anion contact atom> (rev2, types.anion_contact)
    pair_coeff <anion contact> <t> ...     for every solvent type t, sigma = geometric x sigma_an_solv_scale (rev3)

eps for the cross terms is the geometric mean of the diagonals (what `pair_modify mix
geometric` would give), so with q_scale=1 and sigma left at its geometric value the output
reproduces the un-modified system exactly. Only sigma is changed.

    python render_params.py --salt pf6 --data data.lmp --in-lmp in.lmp \
        --q-scale 0.92 --sigma-li-oec 2.45 --sigma-li-odmc 2.60 --sigma-li-fp 2.70 [--out params.inc]
Omitted sigmas default to geometric. Also writes <out>.json (inputs + resolved numbers).
"""
import argparse, json, math, re, sys, collections

ap = argparse.ArgumentParser()
ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--salt", required=True)
ap.add_argument("--data", required=True)
ap.add_argument("--in-lmp", required=True, help="file holding the diagonal pair_coeff lines: pair.lmp (fftool) or in.lmp")
ap.add_argument("--q-scale", type=float, default=None, help="ABSOLUTE ion charge scale (default = q_ref, i.e. the charges already in data.lmp)")
ap.add_argument("--sigma-li-oec", type=float, default=None)
ap.add_argument("--sigma-li-odmc", type=float, default=None)
ap.add_argument("--sigma-li-fp", type=float, default=None, help="Li-<types.anion_contact> sigma (A)")
ap.add_argument("--sigma-an-solv-scale", type=float, default=None,
                help="multiplier on the geometric sigma of every <anion_contact>-solvent pair (rev3; default 1.0)")
ap.add_argument("--out", default="params.inc")
ap.add_argument("--no-bounds", action="store_true", help="skip the bounds check")
a = ap.parse_args()

cfg = json.load(open(a.config))[a.salt]
T = cfg["types"]
QREF = cfg["q_ref"]                     # the charge scale already baked into data.lmp
qs = QREF if a.q_scale is None else a.q_scale
if T is None: sys.exit(f"{a.salt}: 'types' not filled in bo_config.json yet")

# ---- data.lmp: names, charges, counts
L = [l.rstrip() for l in open(a.data)]
mi = L.index("Masses"); name2id, id2name = {}, {}
j = mi + 2
while L[j].strip():
    p = L[j].split("#"); tid = int(p[0].split()[0]); nm = p[1].split()[0]
    name2id[nm] = tid; id2name[tid] = nm; j += 1
ai = L.index("Atoms") + 2
q_of, n_of = {}, collections.Counter()
while ai < len(L) and L[ai].strip():
    p = L[ai].split("#")[0].split(); t = int(p[2]); q = float(p[3])
    if t in q_of and abs(q_of[t] - q) > 1e-9: sys.exit(f"type {id2name[t]} has non-unique charges; `set type` would be wrong")
    q_of[t] = q; n_of[t] += 1; ai += 1
net0 = sum(q_of[t] * n_of[t] for t in q_of)
if abs(net0) > 1e-4: sys.exit(f"data file not neutral: {net0:.6g}")

# ---- in.lmp: diagonal LJ
diag = {}
rx = re.compile(r"^\s*pair_coeff\s+(\d+)\s+(\d+)\s+(?:[A-Za-z][\w/]*\s+)?([-\d.eE+]+)\s+([-\d.eE+]+)")  # optional hybrid sub-style token
for l in open(a.in_lmp):
    m = rx.match(l)
    if m and m.group(1) == m.group(2) and not l.lstrip().startswith("#"):
        diag[int(m.group(1))] = (float(m.group(3)), float(m.group(4)))
missing = [id2name[t] for t in id2name if t not in diag]
if missing: sys.exit(f"no diagonal pair_coeff found in --in-lmp file for: {missing} (add e.g. 'pair_coeff 10 10 ...' for the new type)")

def tid(nm):
    if nm not in name2id: sys.exit(f"type name {nm!r} not in data.lmp Masses (have {sorted(name2id)}). Run split_o_type.py?")
    return name2id[nm]

# ---- charges
s = qs / QREF                          # multiplier applied to the data-file charges
new_q = {tid(nm): q_of[tid(nm)] * s for nm in T["scale_charge"]}
net = sum((new_q.get(t, q_of[t])) * n_of[t] for t in q_of)
if abs(net) > 1e-5: sys.exit(f"scaled system not neutral (net {net:.3g}); scale_charge must cover all ions")

# ---- Li-O cross terms
li = tid(T["cation"])
def cross(onm, sig):
    o = tid(onm); e = math.sqrt(diag[li][0] * diag[o][0]); g = math.sqrt(diag[li][1] * diag[o][1])
    return o, e, g, (g if sig is None else sig)
terms = {"sigma_li_oec": cross(T["carbonyl_ec"], a.sigma_li_oec),
         "sigma_li_odmc": cross(T["carbonyl_dmc"], a.sigma_li_odmc)}
if "sigma_li_fp" in cfg["params"]:
    if "anion_contact" not in T: sys.exit("params has sigma_li_fp but types has no anion_contact")
    terms["sigma_li_fp"] = cross(T["anion_contact"], a.sigma_li_fp)
elif a.sigma_li_fp is not None:
    sys.exit("--sigma-li-fp given but bo_config params has no sigma_li_fp")

# ---- anion contact atom vs every solvent atom type: one shared sigma multiplier (rev3).
# "solvent" = every type that is not an ion (ions = types.scale_charge)
an_terms = []
s_an = 1.0 if a.sigma_an_solv_scale is None else a.sigma_an_solv_scale
if "sigma_an_solv_scale" in cfg["params"]:
    fpt = tid(T["anion_contact"])
    for t in sorted(id2name):
        if id2name[t] in T["scale_charge"]: continue
        e = math.sqrt(diag[fpt][0] * diag[t][0]); g = math.sqrt(diag[fpt][1] * diag[t][1])
        an_terms.append((t, e, g, g * s_an))
elif a.sigma_an_solv_scale is not None:
    sys.exit("--sigma-an-solv-scale given but bo_config params has no sigma_an_solv_scale")

if not a.no_bounds:
    P = cfg["params"]
    chk = {"q_scale": qs, **{k: v[3] for k, v in terms.items()}}
    if an_terms: chk["sigma_an_solv_scale"] = s_an
    for k, v in chk.items():
        if not (P[k]["lo"] - 1e-12 <= v <= P[k]["hi"] + 1e-12):
            sys.exit(f"{k}={v} outside bounds [{P[k]['lo']}, {P[k]['hi']}] (use --no-bounds to override)")

out = [f"# generated by render_params.py -- salt {a.salt}; do not hand-edit",
       f"# q_scale {qs:.6f} (x{s:.6f} on data.lmp charges)  " + "  ".join(f"{k} {v[3]:.6f}" for k, v in terms.items())
       + (f"  sigma_an_solv_scale {s_an:.6f}" if an_terms else "")]
for nm in T["scale_charge"]:
    t = tid(nm); out.append(f"set type {t} charge {new_q[t]:.8f}   # {nm}  (data.lmp {q_of[t]:.6f})")
for key, (o, e, g, sg) in terms.items():
    i, k = sorted((li, o))                       # LAMMPS only reads pair_coeff with i<=j
    out.append(f"pair_coeff {i} {k} {e:.8f} {sg:.6f}   # {id2name[li]}-{id2name[o]}  ({key}; geometric sigma {g:.6f})")
for t, e, g, sg in an_terms:
    i, k = sorted((fpt, t))
    out.append(f"pair_coeff {i} {k} {e:.8f} {sg:.6f}   # {id2name[fpt]}-{id2name[t]}  (sigma_an_solv_scale; geometric sigma {g:.6f})")
open(a.out, "w").write("\n".join(out) + "\n")
json.dump({"salt": a.salt, "q_scale": qs, "q_multiplier": s, **{k: v[3] for k, v in terms.items()},
           **({"sigma_an_solv_scale": s_an} if an_terms else {}),
           "geometric_sigma": {k: v[2] for k, v in terms.items()},
           "net_charge": net, "data": a.data, "in_lmp": a.in_lmp},
          open(a.out + ".json", "w"), indent=1)
print("\n".join(out)); print(f"# net charge after scaling: {net:.2e}")