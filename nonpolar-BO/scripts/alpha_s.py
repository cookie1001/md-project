#!/usr/bin/env python3
"""
alpha_s.py -- quick standalone check of Li-anion contact pairing for one run (not part of the BO).

  alpha_s      = fraction of Li+ with NO anion in the first shell (static dissociation, as in the
                 Digital Discovery 2025 MLIP paper, Fig. 5b: free-cation fraction)
  1 - alpha_s  = fraction of Li+ with >= 1 contact anion
  CN_anion     = mean contact anions per Li (>= 1 - alpha_s; equal if no Li has 2+ anions)
  p(k)         = fraction of Li with exactly k contact anions

Same RDF / floating-cutoff settings as analyse_run.py (contact atom = FP; solvation_analysis counts
each anion once however many F are inside the cutoff). --cutoff fixes the radius instead.

    python alpha_s.py dump.lammpstrj --data data.lmp --cation-sel "type 10" --anion-sel "type 8" \
        --anion-coord-sel "type 9" --start-step 500000 --cutoff-max 5
"""
import argparse, warnings
from solvation_analysis import Solute
from md_common import load_trajectory

ap = argparse.ArgumentParser()
ap.add_argument("dump"); ap.add_argument("--data", required=True)
ap.add_argument("--cation-sel", required=True); ap.add_argument("--anion-sel", required=True)
ap.add_argument("--anion-coord-sel", required=True)
ap.add_argument("--start-step", type=int, default=0); ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--dedupe", action="store_true")
ap.add_argument("--cutoff-max", type=float, default=4.0, help="trough search upper edge (A); use the same value as analyse_run")
ap.add_argument("--cutoff", type=float, default=None, help="fixed Li-anion radius (A) instead of the floating trough")
ap.add_argument("--rdf-nbins", type=int, default=100)
a = ap.parse_args()

FALLBACK = 3.0
u, cations, anions = load_trajectory(a.dump, a.data, a.cation_sel, a.anion_sel,
                                     dedupe=a.dedupe, start_step=a.start_step, stride=a.stride)
an_coord = u.select_atoms(f"(byres ({a.anion_sel})) and ({a.anion_coord_sel})")

kw = dict(solute_name="Li",
          kernel_kwargs={"default": FALLBACK, "failure_behavior": "warn", "cutoff_region": (1.5, a.cutoff_max)},
          rdf_init_kwargs={"norm": "rdf", "range": (0.0, 10.0), "nbins": a.rdf_nbins})
if a.cutoff is not None: kw["radii"] = {"ANION": a.cutoff}
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    s = Solute.from_atoms(cations, {"ANION": an_coord}, **kw)
    s.run()

cut = float(s.radii["ANION"])
cn = float(s.coordination.coordination_numbers.get("ANION", 0.0))
paired = float(s.pairing.solvent_pairing.get("ANION", 0.0))
alpha_s = 1.0 - paired

# distribution of contact anions per Li, from the shell data (one row per anion per Li per frame)
d = s.solvation_data.reset_index()
d = d[d["solvent"] == "ANION"]
k_per = d.groupby(["frame", "solute_ix"])["solvent_ix"].nunique()        # only Li with >= 1 anion
n_tot = len(u.trajectory) * len(cations)
counts = k_per.value_counts().sort_index()
p = {0: 1.0 - counts.sum() / n_tot, **{int(k): v / n_tot for k, v in counts.items()}}

print(f"\n{len(u.trajectory)} frames from step {a.start_step}; {len(cations)} Li, {len(anions)} anions")
print(f"Li-anion cutoff  {cut:.2f} A" + ("  (fixed)" if a.cutoff is not None else
      "  ** FALLBACK (no trough) **" if abs(cut - FALLBACK) < 1e-9 else "  (floating trough)"))
print(f"CN_anion         {cn:.4f}   mean contact anions per Li")
print(f"1 - alpha_s      {paired:.4f}   Li with >= 1 contact anion")
print(f"alpha_s          {alpha_s:.4f}   Li with no anion (free cations)")
print("p(k) contact anions per Li: " + "  ".join(f"k={k}: {v:.4f}" for k, v in p.items()))
print("reference (MLIP, DD 2025 Fig. 5b, x_EC ~0.56): alpha_s ~0.73 +- 0.08  ->  1 - alpha_s ~0.19-0.35")
if wl: print("warnings:", "; ".join(sorted({str(w.message) for w in wl})))