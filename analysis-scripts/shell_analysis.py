#!/usr/bin/env python3
"""
shell_analysis.py -- Li solvation-shell composition and solvent residence times (solvation_analysis), with CSVs for R.

Same selections and cutoff search as analyse_run.py. Run it on each charge-scale case (0.7 baseline, q078, r9_m3)
and compare: composition bar chart from composition.csv, residence times from residence.csv, decay curves from
autocorr.csv.

    python shell_analysis.py dump.prod.lammpstrj --data data.nvt_start.lmp --label m3 \
        --cation-sel "type 10" --anion-sel "type 8" --anion-coord-sel "type 9" --ec-sel "type 7" --dmc-sel "type 4" \
        --o-sel "type 2 or type 6" --cutoff-max 5 --window-ns 20 --out shell_m3

Residence time = the lag at which the Li-solvent contact autocorrelation falls to 1/e (Self, Fong & Persson,
ACS Energy Lett. 2019). Only meaningful if the curve in autocorr.csv decays to ~0 inside the window; the script
warns if it does not. Memory grows with frames x Li x solvent molecules: keep --window-ns modest (10-20 ns).
"""
import argparse, csv, os, sys, warnings
import numpy as np
import MDAnalysis as mda
from solvation_analysis import Solute
from contacts import contact_distances, print_contacts

ap = argparse.ArgumentParser()
ap.add_argument("dump"); ap.add_argument("--data", required=True); ap.add_argument("--label", default="run")
ap.add_argument("--cation-sel", required=True); ap.add_argument("--anion-sel", required=True)
ap.add_argument("--anion-coord-sel", required=True)
ap.add_argument("--ec-sel", required=True); ap.add_argument("--dmc-sel", required=True); ap.add_argument("--o-sel", required=True)
ap.add_argument("--start-step", type=int, default=0)
ap.add_argument("--window-ns", type=float, default=20.0, help="length of trajectory analysed (from --start-step)")
ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--timestep-fs", type=float, default=2.0)
ap.add_argument("--cutoff-max", type=float, default=5.0)
ap.add_argument("--out", default="shell")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

u = mda.Universe(a.data, a.dump, topology_format="DATA", format="LAMMPSDUMP")
step0 = u.trajectory[0].data["step"]; dstep = u.trajectory[1].data["step"] - step0
dt_ps = dstep * a.timestep_fs / 1000 * a.stride
f0 = max(0, -(-(a.start_step - step0) // dstep))
f1 = min(len(u.trajectory), f0 + int(round(a.window_ns * 1e3 / (dstep * a.timestep_fs / 1000))) + 1)
print(f"frames {f0}-{f1} (stride {a.stride}) -> {len(range(f0, f1, a.stride))} frames x {dt_ps:g} ps")
u.transfer_to_memory(start=f0, stop=f1, step=a.stride, verbose=True)

cations = u.select_atoms(a.cation_sel)
ec_coord = u.select_atoms(f"(byres ({a.ec_sel})) and ({a.o_sel})")
dmc_coord = u.select_atoms(f"(byres ({a.dmc_sel})) and ({a.o_sel})")
an_coord = u.select_atoms(f"(byres ({a.anion_sel})) and ({a.anion_coord_sel})")
for nm, g in (("Li", cations), ("EC O", ec_coord), ("DMC O", dmc_coord), ("anion F", an_coord)):
    if len(g) == 0: sys.exit(f"selection for {nm} matched no atoms")

with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    solute = Solute.from_atoms(
        cations, {"EC": ec_coord, "DMC": dmc_coord, "ANION": an_coord}, solute_name="Li",
        analysis_classes=["pairing", "coordination", "speciation", "residence"],
        kernel_kwargs={"default": 3.0, "failure_behavior": "warn", "cutoff_region": (1.5, a.cutoff_max)},
        rdf_init_kwargs={"norm": "rdf", "range": (0.0, 10.0), "nbins": 400})
    solute.run()
for w in sorted({str(w.message) for w in wl}): print("WARNING:", w)

cn = solute.coordination.coordination_numbers
print(f"=== {a.label} ===")
print("cutoffs (A): " + "  ".join(f"{k} {float(v):.2f}" for k, v in solute.radii.items()))
print("CN: " + "  ".join(f"{k} {float(cn.get(k, 0)):.3f}" for k in ("EC", "DMC", "ANION")))

# --- contact distances (contacts.py): first g(r) peak and mean Li-X inside the cutoff
anions = u.select_atoms(a.anion_sel)
contacts = contact_distances(u, cations, {"O(EC)": ec_coord, "O(DMC)": dmc_coord, "anion": an_coord, "anion centre": anions},
                             cutoffs={"O(EC)": solute.radii["EC"], "O(DMC)": solute.radii["DMC"],
                                      "anion": solute.radii["ANION"], "anion centre": 4.5})
print_contacts(contacts)
with open(f"{a.out}/contacts.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["label", "pair", "peak_A", "g_peak", "mean_A", "cutoff_A", "pairs_per_li"])
    for k, v in contacts.items():
        w.writerow([a.label, f"Li-{k}", v["peak_A"], v["g_peak"], v["mean_A"], v["cutoff_A"], v["n_pairs"]])

# --- shell composition: fraction of Li shells with each (n_EC, n_DMC, n_ANION)
sp = solute.speciation.speciation_fraction.copy()
for k in ("EC", "DMC", "ANION"):
    if k not in sp.columns: sp[k] = 0
sp = sp.rename(columns={"fraction": "count"}).sort_values("count", ascending=False)
sp[["EC", "DMC", "ANION", "count"]].rename(columns={"count": "fraction"}).assign(label=a.label) \
    .to_csv(f"{a.out}/composition.csv", index=False)
print("\nmost common shells (EC, DMC, anion): fraction")
for _, r in sp.head(8).iterrows():
    print(f"  ({int(r['EC'])}, {int(r['DMC'])}, {int(r['ANION'])})  {r['count']:.3f}")

# --- pairing classes from the anion count: free of anions / one anion (contact pair) / two or more (aggregate)
na = sp["ANION"].astype(int)
cls = {"no anion (SSIP)": sp["count"][na == 0].sum(), "one anion (CIP)": sp["count"][na == 1].sum(),
       "2+ anions (AGG)": sp["count"][na >= 2].sum()}
with open(f"{a.out}/pairing_classes.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["label", "class", "fraction"])
    for k, v in cls.items(): w.writerow([a.label, k, v])
tot = sp["count"].sum()
if tot < 0.99: print(f"NOTE: shells listed cover {tot:.3f} of Li-frames; the rest had an empty first shell")
print("\npairing classes: " + "  ".join(f"{k} {v:.3f}" for k, v in cls.items()))

# --- residence times (frames -> ps)
res = solute.residence
rt = {k: float(v) * dt_ps for k, v in res.residence_times_cutoff.items()}
rf = {k: float(v) * dt_ps for k, v in res.residence_times_fit.items()}
with open(f"{a.out}/residence.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["label", "species", "tau_1overe_ps", "tau_fit_ps"])
    for k in rt: w.writerow([a.label, k, rt[k], rf.get(k, np.nan)])
ac = res._auto_covariances
nmax = max(len(v) for v in ac.values())
with open(f"{a.out}/autocorr.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["label", "species", "lag_ps", "acf"])
    for k, v in ac.items():
        for i, x in enumerate(v): w.writerow([a.label, k, i * dt_ps, x])
print("\nresidence time (1/e), ps: " + "  ".join(f"{k} {rt[k]:.0f}" for k in rt))
print("residence time (exp fit), ps: " + "  ".join(f"{k} {rf[k]:.0f}" for k in rf))
for k, v in ac.items():
    if np.min(v) > 0.1: print(f"WARNING: {k} autocorrelation never drops below 0.1 -- lengthen --window-ns")
print(f"\nwrote {a.out}/composition.csv, pairing_classes.csv, residence.csv, autocorr.csv, contacts.csv")