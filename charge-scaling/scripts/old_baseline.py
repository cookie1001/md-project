#!/usr/bin/env python3
"""
baseline.py -- MSD, ion self-diffusion coefficients, density, and Li+
solvation-shell composition (via solvation_analysis[1]) from a LAMMPS
trajectory, for OTF / FSI / PF6 electrolyte systems.

Usage:
    python baseline.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type Li" --anion-sel "type P" \
        --ec-sel "type 3" --dmc-sel "type 7"

--cation-sel/--anion-sel select a single representative atom per ion, used
for MSD (translational diffusion doesn't care which atom you track).
--ec-sel/--dmc-sel likewise select a single atom unique to each EC/DMC
molecule -- internally expanded via MDAnalysis's `byres` to the full
residue, since solvation_analysis needs whole molecules to correctly
identify which atom coordinates Li+ (not necessarily the one you selected).
Requires atom_style full (per-atom molecule IDs) in the LAMMPS data file
for `byres` to resolve correctly -- true for fftool-generated systems.

[1] Cohen et al. (2023), SolvationAnalysis, JOSS 8(84), 5183.
    https://doi.org/10.21105/joss.05183
"""
import argparse, json, os, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import MDAnalysis as mda
from MDAnalysis.analysis.msd import EinsteinMSD
from solvation_analysis import Solute
from MDAnalysis.analysis.rdf import InterRDF

AMU_TO_G = 1.66053906660e-24


def dedupe_dump(infile, outfile):
    """Remove duplicate ITEM: TIMESTEP blocks, keeping the LAST occurrence of
    each (a restart continuation's version), written back in ascending order."""
    lines = open(infile).readlines()
    starts = [i for i, l in enumerate(lines) if l.startswith("ITEM: TIMESTEP")]
    starts.append(len(lines))
    seen = {}
    for k in range(len(starts) - 1):
        step = int(lines[starts[k] + 1].strip())
        seen[step] = (starts[k], starts[k + 1])
    with open(outfile, "w") as f:
        for step in sorted(seen):
            s, e = seen[step]
            f.writelines(lines[s:e])


def self_diffusion(atomgroup, dt_ps, start_frac, end_frac):
    """D via MSD(t) = 6*D*t, fit over the middle [start_frac, end_frac] of the
    curve -- skips the short-time ballistic region and the noisy long-lag
    tail (fewer independent time-origin windows contribute out there)."""
    calc = EinsteinMSD(atomgroup, select="all", msd_type="xyz", fft=True)
    calc.run()
    msd = calc.results.timeseries  # Angstrom^2
    n = len(msd)
    t = np.arange(n) * dt_ps
    n0, n1 = int(start_frac * n), int(end_frac * n)
    slope, _ = np.polyfit(t[n0:n1], msd[n0:n1], 1)  # A^2/ps
    D = slope * 1e-20 / 1e-12 / 6.0  # A^2/ps -> m^2/s, /(2*ndim) with ndim=3
    return D, msd, t


def main():
    ap = argparse.ArgumentParser(description="MSD / diffusion / density / solvation baseline from a LAMMPS trajectory.")
    ap.add_argument("dump", help="LAMMPS dump/trajectory file")
    ap.add_argument("--data", required=True, help="LAMMPS data file (topology: types, masses, molecule ids)")
    ap.add_argument("--salt", required=True, choices=["otf", "fsi", "pf6"])
    ap.add_argument("--cation-sel", required=True, help='MDAnalysis selection for the cation, e.g. "type Li"')
    ap.add_argument("--anion-sel", required=True, help='MDAnalysis selection for one representative anion atom (used for MSD)')
    ap.add_argument("--ec-sel", required=True, help='MDAnalysis selection for one atom unique to each EC molecule, e.g. "type 3" (expanded to the full molecule via byres for solvation analysis)')
    ap.add_argument("--dmc-sel", required=True, help='MDAnalysis selection for one atom unique to each DMC molecule, e.g. "type 7" (expanded to the full molecule via byres for solvation analysis)')
    ap.add_argument("--dt-ps", type=float, default=1.0, help="time between dumped frames, in ps")
    ap.add_argument("--start-step", type=int, default=0, help="skip frames before this LAMMPS step (drop equilibration)")
    ap.add_argument("--dedupe", action="store_true", help="remove duplicate TIMESTEP blocks first (restart overlap)")
    ap.add_argument("--fit-start-frac", type=float, default=0.2)
    ap.add_argument("--fit-end-frac", type=float, default=0.8)
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="msd.png")
    args = ap.parse_args()

    traj = args.dump
    if args.dedupe:
        clean = str(Path(args.dump).with_suffix("")) + ".clean.lammpstrj"
        if not os.path.exists(clean):
            print(f"Deduplicating -> {clean} ...")
            dedupe_dump(args.dump, clean)
        traj = clean

    u = mda.Universe(args.data, traj, topology_format="DATA", format="LAMMPSDUMP")

    # single representative atoms, for MSD
    cations = u.select_atoms(args.cation_sel)
    anions = u.select_atoms(args.anion_sel)
    if len(cations) == 0 or len(anions) == 0:
        sys.exit(f"Selection matched no atoms (cation: {len(cations)}, anion: {len(anions)}). "
                  f"Check --cation-sel/--anion-sel -- if your data file uses numeric types "
                  f"rather than type labels, try e.g. --cation-sel 'type 9'.")

    # full-residue groups, for solvation_analysis
    ec_residues = u.select_atoms(f"byres {args.ec_sel}")
    dmc_residues = u.select_atoms(f"byres {args.dmc_sel}")
    anion_residues = u.select_atoms(f"byres {args.anion_sel}")
    if len(ec_residues) == 0 or len(dmc_residues) == 0:
        sys.exit(f"Selection matched no atoms (ec: {len(ec_residues)}, dmc: {len(dmc_residues)}). "
                  f"Check --ec-sel/--dmc-sel.")

    start_frame = 0
    for i, ts in enumerate(u.trajectory):
        if ts.data.get("step", 0) >= args.start_step:
            start_frame = i
            break
    print(f"Using {len(u.trajectory) - start_frame}/{len(u.trajectory)} frames from step "
          f"{u.trajectory[start_frame].data.get('step', '?')} onward "
          f"({len(cations)} cations, {len(anions)} anions)")
    u.transfer_to_memory(start=start_frame)

    D_cat, msd_cat, t_cat = self_diffusion(cations, args.dt_ps, args.fit_start_frac, args.fit_end_frac)
    D_an, msd_an, t_an = self_diffusion(anions, args.dt_ps, args.fit_start_frac, args.fit_end_frac)

    total_mass_amu = u.atoms.masses.sum()  # fixed, same every frame
    densities = [total_mass_amu * AMU_TO_G / (np.prod(ts.dimensions[:3]) * 1e-24) for ts in u.trajectory]
    density = np.mean(densities)



    n_types = len(np.unique(u.atoms.types))
    for t in range(1, n_types + 1):
        n = len(u.select_atoms(f"type {t}"))
        print(f"{t}: {n:5d} atoms")

    # --- Li+ solvation shell (Cohen et al. 2023, JOSS 8(84), 5183) ---
    anion_label = args.salt.upper()
    solute = Solute.from_atoms(
        cations,
        {"EC": ec_residues, "DMC": dmc_residues, anion_label: anion_residues},
        solute_name="Li",
    )
    solute.run()

    print("\n=== Li+ first solvation shell (solvation_analysis) ===")
    coord = solute.coordination.coordination_numbers
    total_N = sum(coord.values())
    for name, n in coord.items():
        print(f"{name:>8s}: N = {n:.3f}  (cutoff {solute.radii[name]:.2f} A)")
    print(f"{'total':>8s}: N = {total_N:.3f}")

    rdf_out = str(Path(args.out).with_name(Path(args.out).stem + "_rdf"))
    for name, group in solute.solvents.items():
        rdf = InterRDF(cations, group, range=(0.0, 10.0))
        rdf.run()
        plt.figure(figsize=(5, 3.5))
        plt.plot(rdf.results.bins, rdf.results.rdf)
        plt.axvline(solute.radii[name], color="k", ls="--", label=f"cutoff = {solute.radii[name]:.2f} A")
        plt.xlabel("r / A"); plt.ylabel("g(r)"); plt.title(f"Li-{name}")
        plt.legend(); plt.tight_layout()
        plt.savefig(f"{rdf_out}_{name}.png", dpi=140)
        plt.close()
    print(f"RDF/cutoff plots saved to {rdf_out}_<solvent>.png")

    ref = json.load(open(args.ref))[args.salt]

    def report(name, val, target, unit=""):
        if target is None:
            print(f"{name:>12s}: {val:.4e}{unit}")
        else:
            err = 100 * (val - target) / target
            print(f"{name:>12s}: {val:.4e}{unit}  (exp {target:.4e}{unit}, {err:+.2f}%)")

    print(f"\n=== {args.dump} | salt={args.salt.upper()} ===")
    report("density", density, ref.get("density_gcm3"), " g/cm3")
    report("D(cation)", D_cat, ref.get("D_cation_m2s"), " m2/s")
    report("D(anion)", D_an, ref.get("D_anion_m2s"), " m2/s")

    plt.figure(figsize=(5, 3.5))
    plt.plot(t_cat, msd_cat, label="cation")
    plt.plot(t_an, msd_an, label="anion")
    plt.xlabel("time / ps"); plt.ylabel("MSD / A^2"); plt.legend(); plt.tight_layout()
    plt.savefig(args.out, dpi=140)
    print(f"\nMSD plot saved to {args.out}")


if __name__ == "__main__":
    main()