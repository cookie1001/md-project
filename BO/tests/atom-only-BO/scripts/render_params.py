#!/usr/bin/env python3
"""
render_params.py (per-atom) -- write params.inc for one evaluation of the per-atom-only BO.

in.lmp includes pair_diag.lmp (diagonal pair_coeff only) then params.inc, with `pair_modify mix geometric`,
so every cross term is mixed from the diagonals. This script only changes per-atom quantities:

    set type <ion> charge <q x q_scale>          Li, P, FP (types.scale_charge)
    pair_coeff Li Li  <eps_li> <sigma_li>        eps_li = 10**eps_li_log10, sigma_li from r_lio (below)
    pair_coeff FP FP  <eps_FP unchanged> <sigma_fp>

Li+ is sampled as (r_lio, eps_li_log10), not (sigma_li, eps_li): r_lio is the Li-O(carbonyl) distance where the
geometrically mixed Li-O LJ equals +U (bo_config reparam.U_kcal, 2 kcal/mol) on its repulsive side. With
x = (sigma_LiO/r)^6, 4 eps_LiO (x^2 - x) = U gives x = (1 + sqrt(1 + U/eps_LiO))/2, so
sigma_LiO = r x^(1/6) and sigma_li = sigma_LiO^2 / sigma_O (eps_LiO = sqrt(eps_li eps_O)). Same force field; only the
coordinates change. sigma_li is derived and written to the .json.

No pair-specific terms. With q_scale 1 and the CL&P values it reproduces the unmodified system.

    python render_params.py --salt pf6 --data data.lmp --in-lmp pair_diag.lmp \
        --q-scale 0.86 --r-lio 1.752 --eps-li-log10 -1.738 --sigma-fp 3.12 [--out params.inc]
Omitted parameters default to the values in pair_diag.lmp. Also writes <out>.json.
"""
import argparse, json, math, re, sys, collections

ap = argparse.ArgumentParser()
ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--salt", required=True)
ap.add_argument("--data", required=True)
ap.add_argument("--in-lmp", required=True, help="file with the diagonal pair_coeff lines (pair_diag.lmp)")
ap.add_argument("--q-scale", type=float, default=None)
ap.add_argument("--r-lio", type=float, default=None, help="Li-O(carbonyl) contact distance (A) at LJ = +U")
ap.add_argument("--eps-li-log10", type=float, default=None)
ap.add_argument("--sigma-fp", type=float, default=None)
ap.add_argument("--out", default="params.inc")
ap.add_argument("--no-bounds", action="store_true")
a = ap.parse_args()

cfg = json.load(open(a.config))[a.salt]
T = cfg["types"]; QREF = cfg["q_ref"]
qs = QREF if a.q_scale is None else a.q_scale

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
    if t in q_of and abs(q_of[t] - q) > 1e-9: sys.exit(f"type {id2name[t]} has non-unique charges")
    q_of[t] = q; n_of[t] += 1; ai += 1
if abs(sum(q_of[t] * n_of[t] for t in q_of)) > 1e-4: sys.exit("data file not neutral")

# ---- diagonal LJ; refuse a file with cross terms (they would override the mixing)
diag = {}
rx = re.compile(r"^\s*pair_coeff\s+(\d+)\s+(\d+)\s+(?:[A-Za-z][\w/]*\s+)?([-\d.eE+]+)\s+([-\d.eE+]+)")
for l in open(a.in_lmp):
    m = rx.match(l)
    if not m: continue
    if m.group(1) != m.group(2): sys.exit(f"{a.in_lmp} has a cross pair_coeff ({l.strip()}); per-atom BO needs diagonals only")
    diag[int(m.group(1))] = (float(m.group(3)), float(m.group(4)))
if set(diag) != set(id2name): sys.exit(f"diagonals missing for {[id2name[t] for t in id2name if t not in diag]}")

li, fp = name2id[T["cation"]], name2id[T["anion_contact"]]
lg_eps = math.log10(diag[li][0]) if a.eps_li_log10 is None else a.eps_li_log10
eps_li = 10 ** lg_eps

# ---- r_lio <-> sigma_li (geometric mixing with the reference carbonyl O)
RP = cfg["reparam"]; U = RP["U_kcal"]
o_ref = name2id[T[RP["o_ref"]]]
for k in ("carbonyl_ec", "carbonyl_dmc"):
    if diag[name2id[T[k]]] != diag[o_ref]: sys.exit(f"{T[k]} LJ differs from {T[RP['o_ref']]}: r_lio would not be one contact for both")
eps_o, sig_o = diag[o_ref]
def sigma_from_r(r, e_li):
    e_lo = math.sqrt(e_li * eps_o); x = (1 + math.sqrt(1 + U / e_lo)) / 2
    return (r * x ** (1 / 6)) ** 2 / sig_o
def r_from_sigma(s_li, e_li):
    e_lo = math.sqrt(e_li * eps_o); x = (1 + math.sqrt(1 + U / e_lo)) / 2
    return math.sqrt(s_li * sig_o) / x ** (1 / 6)
r_lio = r_from_sigma(diag[li][1], eps_li) if a.r_lio is None else a.r_lio
sig_li = sigma_from_r(r_lio, eps_li)
s_lo = math.sqrt(sig_li * sig_o); e_lo = math.sqrt(eps_li * eps_o)
u_chk = 4 * e_lo * ((s_lo / r_lio) ** 12 - (s_lo / r_lio) ** 6)
if abs(u_chk - U) > 1e-6 or not r_lio < s_lo: sys.exit(f"r_lio inversion failed (U {u_chk})")
sig_fp = diag[fp][1] if a.sigma_fp is None else a.sigma_fp

s = qs / QREF
new_q = {name2id[nm]: q_of[name2id[nm]] * s for nm in T["scale_charge"]}
net = sum(new_q.get(t, q_of[t]) * n_of[t] for t in q_of)
if abs(net) > 1e-5: sys.exit(f"scaled system not neutral ({net:.3g})")

vals = {"q_scale": qs, "r_lio": r_lio, "eps_li_log10": lg_eps, "sigma_fp": sig_fp}
if not a.no_bounds:
    P = cfg["params"]
    for k, v in vals.items():
        if not (P[k]["lo"] - 1e-12 <= v <= P[k]["hi"] + 1e-12):
            sys.exit(f"{k}={v} outside bounds [{P[k]['lo']}, {P[k]['hi']}] (use --no-bounds to override)")

out = [f"# generated by render_params.py (per-atom) -- salt {a.salt}; do not hand-edit",
       "# " + "  ".join(f"{k} {v:.6f}" for k, v in vals.items()) + f"  (eps_li {eps_li:.6f} kcal/mol, sigma_li {sig_li:.6f} A)"]
for nm in T["scale_charge"]:
    t = name2id[nm]; out.append(f"set type {t} charge {new_q[t]:.8f}   # {nm}  (data.lmp {q_of[t]:.6f})")
out.append(f"pair_coeff {li} {li} {eps_li:.8f} {sig_li:.6f}   # {T['cation']}  (CL&P {diag[li][0]:.6f} {diag[li][1]:.6f})")
out.append(f"pair_coeff {fp} {fp} {diag[fp][0]:.8f} {sig_fp:.6f}   # {T['anion_contact']}  (eps unchanged; CL&P sigma {diag[fp][1]:.6f})")
open(a.out, "w").write("\n".join(out) + "\n")

# resulting key contacts (geometric mixing), for the record
mix = lambda t1, e1, s1, t2: (math.sqrt(e1 * diag[t2][0]), math.sqrt(s1 * diag[t2][1]))
o_ec, o_dmc = name2id[T["carbonyl_ec"]], name2id[T["carbonyl_dmc"]]
mixed = {"li_oec": mix(li, eps_li, sig_li, o_ec), "li_odmc": mix(li, eps_li, sig_li, o_dmc),
         "li_fp": (math.sqrt(eps_li * diag[fp][0]), math.sqrt(sig_li * sig_fp))}
e_lf, s_lf = mixed["li_fp"]; r_lif = s_lf / ((1 + math.sqrt(1 + U / e_lf)) / 2) ** (1 / 6)   # Li-F contact at LJ = +U (diagnostic)
json.dump({"salt": a.salt, **vals, "sigma_li": sig_li, "eps_li": eps_li, "U_kcal": U, "q_multiplier": s,
           "mixed_eps_sigma": mixed, "r_lif": r_lif, "net_charge": net, "data": a.data, "in_lmp": a.in_lmp},
          open(a.out + ".json", "w"), indent=1)
print("\n".join(out))
print("# mixed: " + "  ".join(f"{k} eps {e:.5f} sigma {g:.4f}" for k, (e, g) in mixed.items()) + f"  | r_lif {r_lif:.3f}  | net charge {net:.1e}")
