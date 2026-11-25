#!/usr/bin/env python3
"""
rdf_types.py -- diagnostic RDFs of one solute atom type against EVERY solvent atom type, split by solvent
(EC vs DMC), using MDAnalysis InterRDF with solvation_analysis' trough finder (same RDF settings as analyse_run.py).

Why per atom type: an RDF against whole molecules (all atoms of each EC/DMC) mixes several distance
populations into one curve and gives the artificial humps. Here every curve is solute-type vs ONE atom
type. byres is used only to decide whether an atom of a shared type (HCC, OSC, ...) belongs to EC or DMC;
the curve itself is still that one atom type, so no humps come from it.

    # anion contact atom vs all solvent types
    python rdf_types.py dump.lammpstrj --data data.lmp --solute FP \
        --ec-sel "type 6" --dmc-sel "type 2" --start-step 1000000 --stride 2 --tag an0.90
    # lithium vs all solvent types (and vs FP)
    python rdf_types.py dump.lammpstrj --data data.lmp --solute Li --extra FP \
        --ec-sel "type 6" --dmc-sel "type 2" --start-step 1000000 --tag r2_p8

--ec-sel / --dmc-sel: any selection that hits one atom in every EC / DMC molecule (the carbonyl O types,
as in analyse_run). Type NAMES come from the data.lmp Masses comments (as in render_params.py).
Writes rdf_<tag>_<solute>.png (grid, trough marked), rdf_<tag>_<solute>.txt (first peak, trough, atom CN)
and, with --html, one solvation_analysis-style plotly figure per pair. With the default
--cutoff-max 6.0 the troughs can differ from analyse_run's (4.0): these are for looking, not for theta.
"""
import argparse, sys, warnings
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from MDAnalysis.analysis.rdf import InterRDF
from solvation_analysis import Solute
from solvation_analysis.rdf_parser import scipy_find_peaks_troughs, identify_cutoff_scipy
from md_common import load_trajectory

ap = argparse.ArgumentParser()
ap.add_argument("dump"); ap.add_argument("--data", required=True)
ap.add_argument("--solute", default="FP", help="solute atom type NAME (e.g. FP, Li)")
ap.add_argument("--extra", nargs="*", default=[], help="extra non-solvent type names to include as partners (e.g. FP for Li)")
ap.add_argument("--ions", nargs="+", default=["Li", "P", "FP"], help="type names that are NOT solvent")
ap.add_argument("--ec-sel", required=True); ap.add_argument("--dmc-sel", required=True)
ap.add_argument("--start-step", type=int, default=0); ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--dedupe", action="store_true")
ap.add_argument("--rdf-range", type=float, default=10.0); ap.add_argument("--rdf-nbins", type=int, default=100)
ap.add_argument("--cutoff-max", type=float, default=6.0, help="trough search upper edge (A); wider than analyse_run's 4.0 on purpose: this is diagnostic")
ap.add_argument("--fallback", type=float, default=3.0)
ap.add_argument("--peak-min-g", type=float, default=1.0, help="a peak must reach at least this g(r) to count as the first peak")
ap.add_argument("--tag", default="run"); ap.add_argument("--html", action="store_true")
a = ap.parse_args()

# ---- type names from data.lmp Masses comments
L = [l.rstrip() for l in open(a.data)]
j = L.index("Masses") + 2; name2id = {}
while L[j].strip():
    p = L[j].split("#"); name2id[p[1].split()[0]] = int(p[0].split()[0]); j += 1
for nm in [a.solute] + a.extra + a.ions:
    if nm not in name2id: sys.exit(f"type name {nm!r} not in data.lmp Masses ({sorted(name2id)})")

u, _, _ = load_trajectory(a.dump, a.data, f"type {name2id[a.solute]}", f"type {name2id[a.solute]}",
                          dedupe=a.dedupe, start_step=a.start_step, stride=a.stride)
solute = u.select_atoms(f"type {name2id[a.solute]}")

# ---- partner groups: each solvent type split into EC / DMC, plus any --extra ion types
partners = {}
for nm, t in sorted(name2id.items(), key=lambda kv: kv[1]):
    if nm in a.ions: continue
    for sv, sel in (("EC", a.ec_sel), ("DMC", a.dmc_sel)):
        g = u.select_atoms(f"(byres ({sel})) and type {t}")
        if len(g): partners[f"{sv}:{nm}"] = g
for nm in a.extra:
    partners[nm] = u.select_atoms(f"type {name2id[nm]}")
if not partners: sys.exit("no partner groups found -- check --ec-sel / --dmc-sel / --ions")

# ---- RDFs: MDAnalysis InterRDF per pair (solvation_analysis' Solute needs one solute atom per molecule,
# which FP is not), then solvation_analysis' own peak/trough finder on each curve -- same settings as analyse_run
vol = float(np.mean([np.prod(ts.dimensions[:3]) for ts in u.trajectory]))
rows, curves = [], {}
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    for k, g_atoms in partners.items():
        r = InterRDF(solute, g_atoms, nbins=a.rdf_nbins, range=(0.0, a.rdf_range), norm="rdf",
                     exclusion_block=None)
        r.run()
        bins, g = r.results.bins, r.results.rdf
        cut = identify_cutoff_scipy(bins, g, cutoff_region=(1.5, a.cutoff_max), failure_behavior="silent", default=None)
        fb = cut is None
        if fb: cut = a.fallback
        peaks, _ = scipy_find_peaks_troughs(bins, g)
        # first REAL peak: must rise above bulk (g >= --peak-min-g); otherwise noise in the near-empty rising
        # edge of a non-contacting pair (e.g. Li-OSC) gets reported as a "peak" with g ~ 0
        peaks = [p for p in peaks if bins[p] >= 1.0 and g[p] >= a.peak_min_g]
        pk = float(bins[peaks[0]]) if len(peaks) else float("nan")
        gp = float(g[peaks[0]]) if len(peaks) else float("nan")
        # atom-based CN: partner ATOMS of this type within the trough, per solute atom
        dr = bins[1] - bins[0]; m = bins <= cut
        cn = float(len(g_atoms) / vol * np.sum(4 * np.pi * bins[m] ** 2 * g[m]) * dr)
        rows.append((k, pk, gp, float(cut), fb, cn)); curves[k] = (bins, g)

# ---- table
out = [f"# {a.tag}: {a.solute} vs each partner atom type | {len(u.trajectory)} frames from step {a.start_step}",
       f"# CN = partner ATOMS of that type inside the trough, per {a.solute} atom (atom count, not molecules: e.g. EC:HCC counts H atoms)",
       f"{'partner':<12} {'1st peak A':>10} {'g(peak)':>8} {'trough A':>9} {'CN':>7}"]
for k, pk, gp, cut, fb, c in rows:
    out.append(f"{k:<12} {pk:10.2f} {gp:8.2f} {cut:9.2f} {c:7.3f}" + ("  (no trough found -> fallback)" if fb else ""))
txt = "\n".join(out); print(txt)
open(f"rdf_{a.tag}_{a.solute}.txt", "w").write(txt + "\n")

# ---- grid figure
n = len(rows); nc = 4; nr = -(-n // nc)
fig, axs = plt.subplots(nr, nc, figsize=(3.4 * nc, 2.6 * nr), squeeze=False)
for ax, (k, pk, gp, cut, fb, c) in zip(axs.flat, rows):
    bins, g = curves[k]
    ax.plot(bins, g, lw=1.3)
    ax.axvline(cut, ls="--" if not fb else ":", c="k", lw=0.9)
    ax.axhline(1.0, c="0.7", lw=0.6)
    ax.set_title(f"{a.solute} – {k}", fontsize=9)
    ax.text(0.97, 0.93, f"peak {pk:.2f} Å\ncut {cut:.2f} Å{' (fb)' if fb else ''}\nCN {c:.2f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=7)
    ax.set_xlim(0, a.rdf_range)
for ax in axs.flat[n:]: ax.axis("off")
for ax in axs[-1]: ax.set_xlabel("r (Å)")
for ax in axs[:, 0]: ax.set_ylabel("g(r)")
fig.suptitle(f"{a.tag}: {a.solute} vs solvent atom types", fontsize=11)
fig.tight_layout(); fig.savefig(f"rdf_{a.tag}_{a.solute}.png", dpi=150)
print(f"wrote rdf_{a.tag}_{a.solute}.png / .txt")

if a.html:
    for k, pk, gp, cut, fb, c in rows:
        fig_h = Solute._plot_solvation_radius(*curves[k], cut)
        fig_h.update_layout(title=f"{a.solute} solvation radius for {k}" + (" (fallback)" if fb else ""))
        fig_h.write_html(f"rdf_{a.tag}_{a.solute}_{k.replace(':', '-')}.html")
    print("wrote per-pair solvation_analysis .html figures")
if wl: print("solvation_analysis warnings:", "; ".join(sorted({str(w.message) for w in wl})))