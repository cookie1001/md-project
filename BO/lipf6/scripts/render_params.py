#!/usr/bin/env python3
"""
render_params.py -- write params.inc (+ params.inc.json) for one point of the final LiPF6 BO.

in.lmp includes pair_diag.lmp (fftool diagonals only) then params.inc, with `pair_modify mix geometric`, so every cross
term is mixed from the diagonals unless an escalation multiplier is active. Per-atom changes:
    set type <ion> charge <q x q_scale>                Li, P, FP
    pair_coeff Li Li  eps_li  sigma_li                 eps_li = 10**eps_li_log10, sigma_li solved from r_lio (below)
    pair_coeff X X    eps_X * 10**anion_eps_log10_scale   sigma_X * anion_sigma_scale     for every anion atom X (P, FP)
Escalation multipliers (bo_config "escalation"; written only when != 1): explicit cross pair_coeff lines for
anion x solvent (sigma and/or eps) and Li x anion (sigma), each = geometric mix x multiplier.

Li+ is sampled as (r_lio, eps_li_log10): r_lio is the Li-O(carbonyl) distance where the mixed Li-O LJ equals +U
(reparam.U_kcal, 1.65 kcal/mol) on its repulsive side. With x = (sigma_LiO/r)^6, 4 eps_LiO (x^2 - x) = U gives
x = (1 + sqrt(1 + U/eps_LiO))/2, so sigma_LiO = r x^(1/6) and sigma_li = sigma_LiO^2 / sigma_O.

    python ../scripts/render_params.py --q-scale 0.75 --r-lio 1.95 --eps-li-log10 -2.0 \
        --anion-sigma-scale 0.95 --anion-eps-log10-scale 0.1            (run inside the point folder)
Omitted parameters take their baseline (CL&P). Bounds are enforced unless --no-bounds. Reads data.lmp and
pair_diag.lmp from the current folder by default. The .json records every effective eps/sigma of interest.
"""
import argparse, json, math, re, sys, collections, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bo_common import load, DEFAULT_CONFIG, param_names

ap = argparse.ArgumentParser()
ap.add_argument("--config", default=DEFAULT_CONFIG)
ap.add_argument("--data", default="data.lmp"); ap.add_argument("--in-lmp", default="pair_diag.lmp")
ap.add_argument("--q-scale", type=float); ap.add_argument("--r-lio", type=float); ap.add_argument("--eps-li-log10", type=float)
ap.add_argument("--anion-sigma-scale", type=float); ap.add_argument("--anion-eps-log10-scale", type=float)
ap.add_argument("--anion-solvent-sigma-mult", type=float); ap.add_argument("--anion-solvent-eps-mult", type=float)
ap.add_argument("--li-anion-sigma-mult", type=float)
ap.add_argument("--out", default="params.inc"); ap.add_argument("--no-bounds", action="store_true")
a = ap.parse_args()

C, P = load(a.config); T = P["types"]

# ---- data.lmp: type names, charges, counts
L = [l.rstrip() for l in open(a.data)]
mi = L.index("Masses"); name2id, id2name = {}, {}
j = mi + 2
while L[j].strip():
    p = L[j].split("#"); tid = int(p[0].split()[0]); nm = p[1].split()[0]; name2id[nm] = tid; id2name[tid] = nm; j += 1
ai = L.index("Atoms") + 2; q_of, n_of = {}, collections.Counter()
while ai < len(L) and L[ai].strip():
    p = L[ai].split("#")[0].split(); t = int(p[2]); q = float(p[3])
    if t in q_of and abs(q_of[t] - q) > 1e-9: sys.exit(f"type {id2name[t]} has non-unique charges")
    q_of[t] = q; n_of[t] += 1; ai += 1
if abs(sum(q_of[t] * n_of[t] for t in q_of)) > 1e-4: sys.exit("data file not neutral")

# ---- diagonals only (cross terms would override the mixing)
diag = {}
rx = re.compile(r"^\s*pair_coeff\s+(\d+)\s+(\d+)\s+(?:[A-Za-z][\w/]*\s+)?([-\d.eE+]+)\s+([-\d.eE+]+)")
for l in open(a.in_lmp):
    m = rx.match(l)
    if not m: continue
    if m.group(1) != m.group(2): sys.exit(f"{a.in_lmp} has a cross pair_coeff ({l.strip()}); diagonals only")
    diag[int(m.group(1))] = (float(m.group(3)), float(m.group(4)))
if set(diag) != set(id2name): sys.exit(f"diagonals missing for {[id2name[t] for t in id2name if t not in diag]}")

li = name2id[T["cation"]]; an_ids = [name2id[n] for n in T["anion"]]; fp = name2id[T["anion_contact"]]
ions = {li, *an_ids}; solvent = [t for t in id2name if t not in ions]

# ---- parameter values (baseline when omitted)
spec = {**P["params"], **{k: v for k, v in P["escalation"].items() if not k.startswith("_")}}
given = {"q_scale": a.q_scale, "r_lio": a.r_lio, "eps_li_log10": a.eps_li_log10, "anion_sigma_scale": a.anion_sigma_scale,
         "anion_eps_log10_scale": a.anion_eps_log10_scale, "anion_solvent_sigma_mult": a.anion_solvent_sigma_mult,
         "anion_solvent_eps_mult": a.anion_solvent_eps_mult, "li_anion_sigma_mult": a.li_anion_sigma_mult}
active = set(param_names(P))
for k, v in given.items():
    if v is not None and k not in active and k in P["escalation"] and v != 1.0:
        sys.exit(f"--{k.replace('_', '-')} {v}: escalation '{k}' is not active in bo_config (set active true first)")
val = {}
for k in given:
    base = spec[k].get("baseline", 1.0) if k in spec else 1.0
    val[k] = base if given[k] is None else given[k]
if not a.no_bounds:
    for k in active:
        if not (spec[k]["lo"] - 1e-12 <= val[k] <= spec[k]["hi"] + 1e-12):
            sys.exit(f"{k}={val[k]} outside bounds [{spec[k]['lo']}, {spec[k]['hi']}] (--no-bounds to override)")

# ---- Li: r_lio <-> sigma_li
RP = P["reparam"]; U = RP["U_kcal"]; o_ref = name2id[T[RP["o_ref"]]]
for k in ("carbonyl_ec", "carbonyl_dmc"):
    if diag[name2id[T[k]]] != diag[o_ref]: sys.exit(f"{T[k]} LJ differs from the reference carbonyl O")
eps_o, sig_o = diag[o_ref]; eps_li = 10 ** val["eps_li_log10"]
e_lo = math.sqrt(eps_li * eps_o); xx = (1 + math.sqrt(1 + U / e_lo)) / 2
sig_li = (val["r_lio"] * xx ** (1 / 6)) ** 2 / sig_o
s_lo = math.sqrt(sig_li * sig_o)
if abs(4 * e_lo * ((s_lo / val["r_lio"]) ** 12 - (s_lo / val["r_lio"]) ** 6) - U) > 1e-6: sys.exit("r_lio inversion failed")

# ---- per-atom values after the BO changes
new = dict(diag); new[li] = (eps_li, sig_li)
ef = 10 ** val["anion_eps_log10_scale"]
for t in an_ids: new[t] = (diag[t][0] * ef, diag[t][1] * val["anion_sigma_scale"])
qs = val["q_scale"] / P["q_ref"]
new_q = {name2id[nm]: q_of[name2id[nm]] * qs for nm in T["scale_charge"]}
net = sum(new_q.get(t, q_of[t]) * n_of[t] for t in q_of)
if abs(net) > 1e-5: sys.exit(f"scaled system not neutral ({net:.3g})")

mix = lambda i, k: (math.sqrt(new[i][0] * new[k][0]), math.sqrt(new[i][1] * new[k][1]))
out = [f"# generated by render_params.py -- final LiPF6 BO; do not hand-edit",
       "# " + "  ".join(f"{k} {v:.6f}" for k, v in val.items() if k in active or v != 1.0)]
for nm in T["scale_charge"]:
    t = name2id[nm]; out.append(f"set type {t} charge {new_q[t]:.8f}   # {nm}  (data.lmp {q_of[t]:.6f})")
out.append(f"pair_coeff {li} {li} {new[li][0]:.8f} {new[li][1]:.6f}   # {id2name[li]}  (CL&P {diag[li][0]:.6f} {diag[li][1]:.6f})")
for t in an_ids:
    out.append(f"pair_coeff {t} {t} {new[t][0]:.8f} {new[t][1]:.6f}   # {id2name[t]}  (CL&P {diag[t][0]:.6f} {diag[t][1]:.6f})")
cross = {}
sm, em, lm = val["anion_solvent_sigma_mult"], val["anion_solvent_eps_mult"], val["li_anion_sigma_mult"]
if sm != 1.0 or em != 1.0:
    for t in an_ids:
        for s in solvent:
            e, g = mix(t, s); cross[(min(t, s), max(t, s))] = (e * em, g * sm, f"{id2name[t]}-{id2name[s]} (anion-solvent x{em:g} eps, x{sm:g} sigma)")
if lm != 1.0:
    for t in an_ids:
        e, g = mix(li, t); cross[(min(li, t), max(li, t))] = (e, g * lm, f"{id2name[li]}-{id2name[t]} (Li-anion x{lm:g} sigma)")
for (i, k), (e, g, why) in sorted(cross.items()):
    out.append(f"pair_coeff {i} {k} {e:.8f} {g:.6f}   # {why}")
open(a.out, "w").write("\n".join(out) + "\n")

# ---- record every effective pair of interest (reported, not scored)
def eff(i, k):
    key = (min(i, k), max(i, k))
    return (cross[key][0], cross[key][1]) if key in cross else mix(i, k)
pairs = {f"{id2name[i]}-{id2name[k]}": eff(i, k) for i, k in
         [(li, name2id[T["carbonyl_ec"]]), (li, fp), (li, name2id[T["anion_centre"]]), (li, li),
          (fp, fp), (fp, name2id[T["carbonyl_ec"]])]}
e_lf, s_lf = eff(li, fp); r_lif = s_lf / ((1 + math.sqrt(1 + U / e_lf)) / 2) ** (1 / 6)
rec = {"salt": "pf6", **val, "active_params": sorted(active), "sigma_li": sig_li, "eps_li": eps_li, "U_kcal": U,
       "charges": {id2name[t]: q for t, q in new_q.items()},
       "per_atom": {id2name[t]: {"eps": new[t][0], "sigma": new[t][1]} for t in sorted(ions)},
       "pairs": {k: {"eps": e, "sigma": s} for k, (e, s) in pairs.items()}, "r_lif_wall": r_lif,
       "n_cross_overrides": len(cross), "net_charge": net, "data": os.path.abspath(a.data)}
json.dump(rec, open(a.out + ".json", "w"), indent=1)
print("\n".join(out))
print(f"# Li-F wall at +U: {r_lif:.3f} A | net charge {net:.1e} | cross overrides {len(cross)}")
