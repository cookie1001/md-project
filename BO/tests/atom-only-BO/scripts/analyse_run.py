#!/usr/bin/env python3
"""
analyse_run.py -- stage-1 (structural) analysis of ONE NPT run for the BO. Imports md_common
(same loading / equilibration cut as baseline.py). Prints a readable summary (pipe to
`tee analysis.txt`) and writes result.json with RAW observables, cutoffs and warning flags;
ingest.py reads that file. Cutoffs float (first RDF trough, solvation_analysis default
settings, 100 bins) -- if one falls back to the 3.0 A default it is flagged, not hidden.

    python analyse_run.py dump.lammpstrj --data data.lmp --salt pf6 --config bo_config.json \
        --cation-sel "type 9" --anion-sel "type 7" --anion-coord-sel "type 8" \
        --ec-sel "type 6" --dmc-sel "type 4" --o-sel "type 2 or type 10" \
        --start-step 1000000 --stride 1 [--cutoff-max 5.0] --params-json params.inc.json --label r1_p3 > analysis.txt

--o-sel is the union of the EC- and DMC-carbonyl O types (each solvent's own O is picked via
byres on --ec-sel/--dmc-sel, as in baseline.py). --start-step drops equilibration (e.g. last 4 ns
of a 5 ns run). Also reports density first-half vs second-half drift as an equilibration check.

CN_ANION (rev2: in theta) = contact anions per Li. Pass the anion's contact atom (FP for PF6) as
--anion-coord-sel: solvation_analysis keeps only the closest atom per solvent molecule (dedupe on
frame, solute atom, residue), so this counts distinct anions with >=1 F inside the Li-F trough,
not F atoms. Needs each anion to be its own molecule ID in data.lmp (fftool does this).
"""
import argparse, json, socket, warnings, datetime, sys
import numpy as np
from solvation_analysis import Solute
from md_common import load_trajectory, density_gcm3
from bo_objective import load_objective, score, objective_hash
from contacts import contact_distances, print_contacts

RDF_RANGE_A, RDF_NBINS = 10.0, 100
FALLBACK = 3.0

ap = argparse.ArgumentParser()
ap.add_argument("dump"); ap.add_argument("--data", required=True)
ap.add_argument("--salt", required=True); ap.add_argument("--config", default="bo_config.json")
ap.add_argument("--cation-sel", required=True); ap.add_argument("--anion-sel", required=True)
ap.add_argument("--anion-coord-sel", required=True)
ap.add_argument("--ec-sel", required=True); ap.add_argument("--dmc-sel", required=True)
ap.add_argument("--o-sel", required=True)
ap.add_argument("--start-step", type=int, default=0); ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--dedupe", action="store_true")
ap.add_argument("--rdf-nbins", type=int, default=RDF_NBINS)
ap.add_argument("--cutoff-max", type=float, default=4.0,
                help="upper edge (A) of the window solvation_analysis searches for the first trough; library default 4.0. "
                     "A trough at/above it is rejected and the cutoff falls back to 3.0 -- raise (e.g. 5.0) if the real minimum is out there")
ap.add_argument("--params-json", default=None, help="params.inc.json from render_params.py")
ap.add_argument("--label", default=""); ap.add_argument("--machine", default=socket.gethostname())
ap.add_argument("--seed", type=int, default=None, help="velocity SEED used (record only)")
ap.add_argument("--out", default="result.json")
a = ap.parse_args()

obj, cfg = load_objective(a.config, a.salt)
u, cations, anions = load_trajectory(a.dump, a.data, a.cation_sel, a.anion_sel,
                                     dedupe=a.dedupe, start_step=a.start_step, stride=a.stride)
n_frames = len(u.trajectory)

# density: mean over analysed frames + first-vs-second-half drift
mass = u.atoms.masses.sum() * 1.66053906660e-24
rho_t = np.array([mass / (np.prod(ts.dimensions[:3]) * 1e-24) for ts in u.trajectory])
density = float(rho_t.mean()); h = len(rho_t) // 2
drift_pct = float(100 * (rho_t[h:].mean() - rho_t[:h].mean()) / density) if h else float("nan")

ec_atoms, dmc_atoms = u.select_atoms(a.ec_sel), u.select_atoms(a.dmc_sel)
ec_coord = u.select_atoms(f"(byres ({a.ec_sel})) and ({a.o_sel})")
dmc_coord = u.select_atoms(f"(byres ({a.dmc_sel})) and ({a.o_sel})")
an_coord = u.select_atoms(f"(byres ({a.anion_sel})) and ({a.anion_coord_sel})")
for nm, g in (("EC", ec_atoms), ("DMC", dmc_atoms), ("EC O", ec_coord), ("DMC O", dmc_coord), ("anion", an_coord)):
    if len(g) == 0: sys.exit(f"selection for {nm} matched no atoms")
if set(ec_coord.indices) & set(dmc_coord.indices):
    sys.exit("EC and DMC oxygen groups overlap -- check --o-sel / --ec-sel / --dmc-sel")

with warnings.catch_warnings(record=True) as wlist:
    warnings.simplefilter("always")
    solute = Solute.from_atoms(
        cations, {"EC": ec_coord, "DMC": dmc_coord, "ANION": an_coord}, solute_name="Li",
        kernel_kwargs={"default": FALLBACK, "failure_behavior": "warn", "cutoff_region": (1.5, a.cutoff_max)},
        rdf_init_kwargs={"norm": "rdf", "range": (0.0, RDF_RANGE_A), "nbins": a.rdf_nbins})
    solute.run()
warn_txt = sorted({str(w.message) for w in wlist})

raw_cn = solute.coordination.coordination_numbers          # a species with zero CN can be absent
cn = {k: float(raw_cn.get(k, 0.0)) for k in ("EC", "DMC", "ANION")}
if cn["EC"] + cn["DMC"] <= 0: sys.exit("no EC/DMC in any Li shell -- check selections")
cut = {k: float(solute.radii[k]) for k in cn}  # EC/DMC/ANION
fallback = {k: bool(abs(cut[k] - FALLBACK) < 1e-9) for k in cn}
sc = score(density, cn["EC"], cn["DMC"], obj, cn_anion=cn["ANION"])

# contact distances (reporting only, not in theta): Li-O(EC), Li-O(DMC), Li-anion contact atom, Li-anion centre
contacts = contact_distances(u, cations, {"O(EC)": ec_coord, "O(DMC)": dmc_coord, "anion": an_coord, "anion centre": anions},
                             cutoffs={"O(EC)": cut["EC"], "O(DMC)": cut["DMC"], "anion": cut["ANION"], "anion centre": 4.5})

params = json.load(open(a.params_json)) if a.params_json else None
res = {
    "label": a.label, "machine": a.machine, "seed": a.seed, "salt": a.salt,
    "when": datetime.datetime.now().isoformat(timespec="seconds"),
    "dump": a.dump, "start_step": a.start_step, "stride": a.stride, "n_frames": n_frames,
    "rdf_nbins": a.rdf_nbins, "cutoff_max": a.cutoff_max, "params": params,
    "observables": {"density": density, "density_drift_pct": drift_pct, "cn_ec": cn["EC"], "cn_dmc": cn["DMC"],
                    "cn_anion": cn["ANION"], "f_ec": sc["f_ec"]},
    "cutoffs": cut, "cutoff_fallback": fallback, "warnings": warn_txt, "contacts": contacts,
    "theta_terms": sc, "objective_hash": objective_hash(obj),
}
json.dump(res, open(a.out, "w"), indent=1)

print(f"=== {a.label or a.dump} | {a.salt} | {n_frames} frames from step {a.start_step} | {a.machine} ===")
if params: print("params: " + "  ".join(f"{k} {params[k]}" for k in ("q_scale", "r_lio", "eps_li_log10", "eps_li", "sigma_li", "sigma_fp") if k in params))
print(f"density      {density:.5f} g/cm3  (target {obj['density']['target_gcm3']}, {100*(density/obj['density']['target_gcm3']-1):+.2f}%)  drift 1st->2nd half {drift_pct:+.3f}%")
for k, nm in (("EC", "cn_ec"), ("DMC", "cn_dmc"), ("ANION", "cn_anion")):
    print(f"CN {k:<6s}    {cn[k]:.4f}  cutoff {cut[k]:.2f} A{'  ** FALLBACK **' if fallback[k] else ''}")
print(f"f_EC         {sc['f_ec']:.4f}  (target {obj['f_ec']['target']})")
print(f"theta {sc['theta']:.3f} = density {sc['t_density']:.3f} + f_EC {sc['t_fec']:.3f} + CN_EC {sc['t_cn_ec']:.3f}"
      f" + CN_DMC {sc['t_cn_dmc']:.3f} + CN_anion {sc['t_cn_anion']:.3f}")
print_contacts(contacts, "contact distances (not in theta)")
if params and "r_lio" in params:
    print(f"  r_lio {params['r_lio']:.3f} -> Li-O peak offset EC {contacts['O(EC)']['peak_A'] - params['r_lio']:+.3f}, "
          f"DMC {contacts['O(DMC)']['peak_A'] - params['r_lio']:+.3f} A"
          + (f";  r_lif {params['r_lif']:.3f} -> Li-F offset {contacts['anion']['peak_A'] - params['r_lif']:+.3f} A" if "r_lif" in params else ""))
if warn_txt: print("WARNINGS:", "; ".join(warn_txt))
print(f"wrote {a.out}")