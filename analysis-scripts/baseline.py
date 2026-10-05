#!/usr/bin/env python3
"""
baseline.py -- MSD, ion self-diffusion coefficients, density, and Li+
solvation-shell composition (via solvation_analysis[1]) from a LAMMPS
trajectory, for OTF / FSI / PF6 electrolyte systems.

Shares its trajectory-loading and MSD machinery with msd_loglog.py via
md_common.py, so both scripts compute MSD identically.

Usage:
    python baseline.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type Li" --anion-sel "type P" \
        --ec-sel "type 3" --dmc-sel "type 7"

--cation-sel/--anion-sel select a single representative atom per ion, used
for MSD (translational diffusion doesn't care which atom you track).
--ec-sel/--dmc-sel likewise select a single atom unique to each EC/DMC
molecule -- used directly (not expanded) for the EC/DMC self-diffusion and
g(r) calculations below, and separately expanded via MDAnalysis's `byres`
to the full residue for solvation_analysis, since coordination-number
detection needs whole molecules to correctly identify which atom
coordinates Li+ (not necessarily the one you selected).
Requires atom_style full (per-atom molecule IDs) in the LAMMPS data file
for `byres` to resolve correctly -- true for fftool-generated systems.

[1] Cohen et al. (2023), SolvationAnalysis, JOSS 8(84), 5183.
    https://doi.org/10.21105/joss.05183
"""
import argparse, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from solvation_analysis import Solute
from MDAnalysis.analysis.rdf import InterRDF

from md_common import load_trajectory, compute_msd, fit_D, density_gcm3, report


def main():
    ap = argparse.ArgumentParser(description="MSD / diffusion / density / solvation baseline from a LAMMPS trajectory.")
    ap.add_argument("dump", help="LAMMPS dump/trajectory file")
    ap.add_argument("--data", required=True, help="LAMMPS data file (topology: types, masses, molecule ids)")
    ap.add_argument("--salt", required=True, choices=["otf", "fsi", "pf6"])
    ap.add_argument("--cation-sel", required=True, help='MDAnalysis selection for the cation, e.g. "type Li"')
    ap.add_argument("--anion-sel", required=True, help='MDAnalysis selection for one representative anion atom (used for MSD)')
    ap.add_argument("--ec-sel", required=True, help='MDAnalysis selection for one atom unique to each EC molecule, e.g. "type 3" (used directly for EC MSD/g(r); expanded via byres to the full molecule for solvation analysis)')
    ap.add_argument("--dmc-sel", required=True, help='MDAnalysis selection for one atom unique to each DMC molecule, e.g. "type 7" (used directly for DMC MSD/g(r); expanded via byres to the full molecule for solvation analysis)')
    ap.add_argument("--dt-ps", type=float, default=1.0, help="time between dumped frames, in ps")
    ap.add_argument("--start-step", type=int, default=0, help="skip frames before this LAMMPS step (drop equilibration)")
    ap.add_argument("--dedupe", action="store_true", help="remove duplicate TIMESTEP blocks first (restart overlap)")
    ap.add_argument("--fit-start-frac", type=float, default=0.2)
    ap.add_argument("--fit-end-frac", type=float, default=0.8)
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="msd.png")
    args = ap.parse_args()

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step,
    )

    # single representative atoms, for EC/DMC MSD + g(r) -- one atom per
    # molecule, the standard convention for both self-diffusion and
    # solvent-coordination RDFs (tracking every atom of the solvent would
    # smear the g(r) peak over carbons/hydrogens that aren't the
    # coordinating site).
    ec_atoms = u.select_atoms(args.ec_sel)
    dmc_atoms = u.select_atoms(args.dmc_sel)
    if len(ec_atoms) == 0 or len(dmc_atoms) == 0:
        raise SystemExit(f"Selection matched no atoms (ec: {len(ec_atoms)}, dmc: {len(dmc_atoms)}). "
                          f"Check --ec-sel/--dmc-sel.")

    # full-residue groups, for solvation_analysis ONLY (coordination-number
    # detection needs the whole molecule, not just the one tracked atom)
    ec_residues = u.select_atoms(f"byres {args.ec_sel}")
    dmc_residues = u.select_atoms(f"byres {args.dmc_sel}")
    anion_residues = u.select_atoms(f"byres {args.anion_sel}")

    t_cat, msd_cat, _ = compute_msd(cations, args.dt_ps)
    t_an, msd_an, _ = compute_msd(anions, args.dt_ps)
    t_ec, msd_ec, _ = compute_msd(ec_atoms, args.dt_ps)
    t_dmc, msd_dmc, _ = compute_msd(dmc_atoms, args.dt_ps)
    D_cat = fit_D(t_cat, msd_cat, args.fit_start_frac, args.fit_end_frac)
    D_an = fit_D(t_an, msd_an, args.fit_start_frac, args.fit_end_frac)
    D_ec = fit_D(t_ec, msd_ec, args.fit_start_frac, args.fit_end_frac)
    D_dmc = fit_D(t_dmc, msd_dmc, args.fit_start_frac, args.fit_end_frac)

    density = density_gcm3(u)

    n_types = len(set(u.atoms.types))
    for ty in range(1, n_types + 1):
        n = len(u.select_atoms(f"type {ty}"))
        print(f"{ty}: {n:5d} atoms")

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

    # g(r): EC/DMC use the single tracked atom per molecule (ec_atoms/
    # dmc_atoms), not the full byres-expanded residue -- an all-atom RDF
    # averages in every carbon/hydrogen along with the actual coordinating
    # site, which isn't the standard way these are plotted. The anion RDF
    # is left on the full residue, unchanged, since only EC/DMC were asked
    # for here; say if you'd like that switched to the single-atom anion
    # selection too, for consistency.
    rdf_groups = {"EC": ec_atoms, "DMC": dmc_atoms, anion_label: anion_residues}
    rdf_out = str(Path(args.out).with_name(Path(args.out).stem + "_rdf"))
    for name, group in rdf_groups.items():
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

    print(f"\n=== {args.dump} | salt={args.salt.upper()} ===")
    report("density", density, ref.get("density_gcm3"), " g/cm3")
    report("D(cation)", D_cat, ref.get("D_cation_m2s"), " m2/s")
    report("D(anion)", D_an, ref.get("D_anion_m2s"), " m2/s")
    # EC/DMC: no reference value to compare against -- report() with
    # target=None just prints the raw number, no (exp ..., err%) tacked on.
    report("D(EC)", D_ec, None, " m2/s")
    report("D(DMC)", D_dmc, None, " m2/s")

    plt.figure(figsize=(5, 3.5))
    plt.plot(t_cat, msd_cat, label="cation")
    plt.plot(t_an, msd_an, label="anion")
    plt.plot(t_ec, msd_ec, label="EC")
    plt.plot(t_dmc, msd_dmc, label="DMC")
    plt.xlabel("time / ps"); plt.ylabel("MSD / A^2"); plt.legend(); plt.tight_layout()
    plt.savefig(args.out, dpi=140)
    print(f"\nMSD plot saved to {args.out}")


if __name__ == "__main__":
    main()