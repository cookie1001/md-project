#!/usr/bin/env python3
"""
baseline.py -- MSD, ion self-diffusion coefficients, density, and Li+
solvation-shell composition (via solvation_analysis[1]) from a LAMMPS
trajectory, for OTF / FSI / PF6 electrolyte systems.

Shares its trajectory-loading and MSD machinery with msd_loglog.py via
md_common.py, so both scripts compute MSD identically.

Usage:
    python baseline.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type 9" --anion-sel "type 7" --anion-coord-sel "type 8" \
        --ec-sel "type 6" --dmc-sel "type 4" --o-sel "type 2" [--drift]

--cation-sel/--anion-sel select a single representative atom per ion, used
for MSD (translational diffusion doesn't care which atom you track).
--ec-sel/--dmc-sel likewise select a single atom unique to each EC/DMC
molecule -- used directly for the EC/DMC self-diffusion (MSD).
--o-sel selects the coordinating (carbonyl) oxygen type shared by EC and DMC.
It is combined with `byres` on --ec-sel/--dmc-sel to get each solvent's OWN
carbonyl oxygens (type alone can't separate EC from DMC), and those oxygen
groups are what Li+ coordination is measured against: both the Li-O g(r)
plots and solvation_analysis (cutoff = first trough of the Li-O RDF, and
coordination number = molecules with a carbonyl O inside that cutoff).
The anion is treated the same way: --anion-coord-sel selects the anion's
coordinating atom type (e.g. F for PF6, sulfonyl O for OTf/FSI) and is combined
with `byres` on --anion-sel to get each anion's OWN coordinating atoms, which get
their own Li-anion g(r), cutoff and CN. Each species is counted separately, so the
anion term does not affect the EC/DMC coordination numbers.
EC/DMC self-diffusion is compared with PGSE-NMR references (interpolated to this
system's x_EC) when reference_data.json has D_ec_m2s / D_dmc_m2s for the salt
(PF6 and FSI only; OTf has none, so the raw value is printed).
Requires atom_style full (per-atom molecule IDs) in the LAMMPS data file
for `byres` to resolve correctly -- true for fftool-generated systems.

Finite-size correction (Yeh-Hummer[2]): every D is reported twice, as computed
from the periodic box ("D(x)") and with the hydrodynamic finite-size correction
("D(x) +YH"):
    D_inf = D_PBC + kB*T*xi / (6*pi*eta*L),   xi = 2.837297 (cubic lattice)
with L the (NVT) box length. The shift is the same for every species. T is
"target_T_K" and eta is "viscosity_Pas" (Pa s), both from reference_data.json
for the salt. Without a viscosity only the uncorrected values are printed.

--drift removes the centre-of-mass drift of the whole system (mass-weighted)
from every frame before the MSDs are computed, so the diffusion coefficients
are not contaminated by net translation of the box contents. It assumes the
trajectory coordinates are unwrapped, as the MSD itself already requires. It
applies to the MSD/D values only; densities, RDFs and solvation analysis use
the untouched coordinates.

[1] Cohen et al. (2023), SolvationAnalysis, JOSS 8(84), 5183.
    https://doi.org/10.21105/joss.05183
[2] Yeh & Hummer (2004), J. Phys. Chem. B 108, 15873.
    https://doi.org/10.1021/jp0477147
"""
import argparse, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from solvation_analysis import Solute

from md_common import load_trajectory, compute_msd, fit_D, density_gcm3, report

KB = 1.380649e-23        # J/K
XI_CUBIC = 2.837297      # Yeh-Hummer constant, cubic periodic box


def yeh_hummer_shift(T, eta_Pas, L_m):
    """Additive finite-size correction to D (m^2/s): kB*T*xi / (6*pi*eta*L)."""
    return KB * T * XI_CUBIC / (6.0 * np.pi * eta_Pas * L_m)


class COMDriftRemover:
    """MDAnalysis on-the-fly transformation: shift each frame so the (mass-weighted)
    COM of `ag` sits at the origin. A rigid translation leaves all relative
    positions, and hence MSDs minus the net drift, unchanged. Stateless, so it
    is safe under random access or repeated iteration; `active` lets it be
    switched off so later analyses see untouched coordinates."""

    def __init__(self, ag):
        self.ag = ag
        self.active = False

    def __call__(self, ts):
        if self.active:
            ts.positions = ts.positions - self.ag.center_of_mass()
        return ts


def main():
    ap = argparse.ArgumentParser(description="MSD / diffusion / density / solvation baseline from a LAMMPS trajectory.")
    ap.add_argument("dump", help="LAMMPS dump/trajectory file")
    ap.add_argument("--data", required=True, help="LAMMPS data file (topology: types, masses, molecule ids)")
    ap.add_argument("--salt", required=True, choices=["otf", "fsi", "pf6"])
    ap.add_argument("--cation-sel", required=True, help='MDAnalysis selection for the cation, e.g. "type 9"')
    ap.add_argument("--anion-sel", required=True, help='MDAnalysis selection for one representative anion atom (used for MSD; expanded via byres to find the anion\'s own coordinating atoms)')
    ap.add_argument("--anion-coord-sel", required=True,
                    help='selection for the anion\'s coordinating atom type, e.g. "type 8" (F for PF6, sulfonyl O for OTf/FSI); '
                         'combined with byres on --anion-sel to get each anion\'s own coordinating atoms for g(r) and solvation analysis')
    ap.add_argument("--ec-sel", required=True, help='MDAnalysis selection for one atom unique to each EC molecule, e.g. "type 6" (used for EC MSD; expanded via byres to find EC\'s own oxygens)')
    ap.add_argument("--dmc-sel", required=True, help='MDAnalysis selection for one atom unique to each DMC molecule, e.g. "type 4" (used for DMC MSD; expanded via byres to find DMC\'s own oxygens)')
    ap.add_argument("--o-sel", required=True,
                    help='selection for the coordinating (carbonyl) oxygen type shared by EC and DMC, e.g. "type 2"; '
                         'combined with byres on --ec-sel/--dmc-sel to get each solvent\'s own oxygens for g(r) and solvation analysis')
    ap.add_argument("--dt-ps", type=float, default=1.0, help="time between dumped frames, in ps")
    ap.add_argument("--start-step", type=int, default=0, help="skip frames before this LAMMPS step (drop equilibration)")
    ap.add_argument("--dedupe", action="store_true", help="remove duplicate TIMESTEP blocks first (restart overlap)")
    ap.add_argument("--fit-start-frac", type=float, default=0.2)
    ap.add_argument("--fit-end-frac", type=float, default=0.8)
    ap.add_argument("--drift", action="store_true",
                    help="remove whole-system centre-of-mass drift from every frame before computing MSDs (needs unwrapped coordinates)")
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="msd.png")
    args = ap.parse_args()

    ref = json.load(open(args.ref))[args.salt]

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step,
        dt_ps=args.dt_ps
    )

    com = np.array([u.atoms.center_of_mass() for ts in u.trajectory])
    print("COM displacement over run (A):", np.linalg.norm(com[-1] - com[0]))
    print("max |COM - COM0| (A):", np.linalg.norm(com - com[0], axis=1).max())

    # single representative atoms, for EC/DMC MSD -- one atom per molecule,
    # the standard convention for self-diffusion
    ec_atoms = u.select_atoms(args.ec_sel)
    dmc_atoms = u.select_atoms(args.dmc_sel)
    if len(ec_atoms) == 0 or len(dmc_atoms) == 0:
        raise SystemExit(f"Selection matched no atoms (ec: {len(ec_atoms)}, dmc: {len(dmc_atoms)}). "
                          f"Check --ec-sel/--dmc-sel.")

    # coordinating oxygens of each solvent: the molecules found via byres on the
    # unique atom, restricted to the shared carbonyl-oxygen type. These groups
    # are used for BOTH the Li-O g(r) and solvation_analysis, so the RDF, the
    # cutoff (first trough of this RDF) and the coordination number all refer
    # to the same atoms.
    ec_coord = u.select_atoms(f"(byres ({args.ec_sel})) and ({args.o_sel})")
    dmc_coord = u.select_atoms(f"(byres ({args.dmc_sel})) and ({args.o_sel})")
    if len(ec_coord) == 0 or len(dmc_coord) == 0:
        raise SystemExit(f"--o-sel matched no oxygens (EC: {len(ec_coord)}, DMC: {len(dmc_coord)}). "
                          f"Check --o-sel against --ec-sel/--dmc-sel.")
    print(f"Li-O groups: {len(ec_coord)} EC oxygens, {len(dmc_coord)} DMC oxygens")

    # anion: coordinating atoms of each anion, same treatment as EC/DMC: the anions
    # found via byres on the representative atom, restricted to --anion-coord-sel.
    anion_coord = u.select_atoms(f"(byres ({args.anion_sel})) and ({args.anion_coord_sel})")
    if len(anion_coord) == 0:
        raise SystemExit(f"--anion-coord-sel matched no atoms. Check --anion-coord-sel against --anion-sel.")
    anion_label = args.salt.upper()
    print(f"Li-{anion_label} group: {len(anion_coord)} anion coordinating atoms")
    site = {"EC": "carbonyl O", "DMC": "carbonyl O", anion_label: "anion coordinating atoms"}

    # --- MSDs, optionally with whole-system COM drift removed ---
    # The transformation is only active while the MSDs are computed, so the
    # density, RDFs and solvation analysis below see untouched coordinates.
    drift_tf = None
    if args.drift:
        drift_tf = COMDriftRemover(u.atoms)
        u.trajectory.add_transformations(drift_tf)
        drift_tf.active = True
        print("COM drift removal: ON (whole-system, mass-weighted)")
    else:
        print("COM drift removal: off")

    t_cat, msd_cat, _ = compute_msd(cations, args.dt_ps)
    t_an, msd_an, _ = compute_msd(anions, args.dt_ps)
    t_ec, msd_ec, _ = compute_msd(ec_atoms, args.dt_ps)
    t_dmc, msd_dmc, _ = compute_msd(dmc_atoms, args.dt_ps)

    if drift_tf is not None:
        drift_tf.active = False

    D_cat = fit_D(t_cat, msd_cat, args.fit_start_frac, args.fit_end_frac)
    D_an = fit_D(t_an, msd_an, args.fit_start_frac, args.fit_end_frac)
    D_ec = fit_D(t_ec, msd_ec, args.fit_start_frac, args.fit_end_frac)
    D_dmc = fit_D(t_dmc, msd_dmc, args.fit_start_frac, args.fit_end_frac)

    # --- Yeh-Hummer finite-size shift ---
    # The analysed trajectory is NVT, so the box is fixed: take L from the box itself.
    u.trajectory[0]
    L_A = float(np.mean(u.dimensions[:3]))
    T_K = ref.get("target_T_K", 298.15)
    eta_Pas = ref.get("viscosity_Pas")
    if eta_Pas is None:
        dD = None
        print("WARNING: no 'viscosity_Pas' in reference data for this salt; "
              "Yeh-Hummer-corrected D values will not be reported.")
    else:
        dD = yeh_hummer_shift(T_K, eta_Pas, L_A * 1e-10)

    density = density_gcm3(u)

    n_types = len(set(u.atoms.types))
    for ty in range(1, n_types + 1):
        n = len(u.select_atoms(f"type {ty}"))
        print(f"{ty}: {n:5d} atoms")

    # --- Li+ solvation shell (Cohen et al. 2023, JOSS 8(84), 5183) ---
    # solvation_analysis builds its own Li-solvent RDF for each group, finds the
    # first trough (the cutoff), then counts molecules with a group atom inside
    # it. norm="rdf" makes that RDF a true g(r) so it can be plotted directly
    # below (the trough position is unchanged by the normalisation).
    solute = Solute.from_atoms(
        cations,
        {"EC": ec_coord, "DMC": dmc_coord, anion_label: anion_coord},
        solute_name="Li",
        kernel_kwargs={"default": 3.0, "failure_behavior": "warn"},
        rdf_init_kwargs={"norm": "rdf", "range": (0.0, 10.0), "nbins": 100},
    )
    solute.run()

    print("\n=== Li+ first solvation shell (solvation_analysis) ===")
    coord = solute.coordination.coordination_numbers
    total_N = sum(coord.values())
    # NOTE: for the multi-atom anion group, check whether solvation_analysis counts
    # coordinating atoms or distinct anions in CN (EC/DMC are unaffected: one carbonyl
    # O per molecule, so atoms == molecules).
    for name, n in coord.items():
        print(f"{name:>8s}: cutoff {solute.radii[name]:.2f} A ({site[name]})")
        report(f"CN({name})", n, ref.get(f"coordination_{name.lower()}"), "")
    print(f"{'total':>8s}: N = {total_N:.3f}")

    # g(r): plotted straight from the RDF solvation_analysis used to find the
    # cutoff, so the dashed line is the trough of exactly this curve.
    rdf_out = str(Path(args.out).with_name(Path(args.out).stem + "_rdf"))
    for name in solute.solvents:
        bins, g = solute.rdf_data["Li"][name]
        title = f"Li-{name} ({site[name]})"
        plt.figure(figsize=(5, 3.5))
        plt.plot(bins, g)
        plt.hlines(1.0, xmin=0, xmax=bins[-1], color="k", ls=":", lw=0.8)
        plt.axvline(solute.radii[name], color="k", ls="--", label=f"cutoff = {solute.radii[name]:.2f} A")
        plt.xlabel("r / A"); plt.ylabel("g(r)"); plt.title(title)
        plt.legend(); plt.tight_layout()
        plt.savefig(f"{rdf_out}_{name}.png", dpi=140)
        plt.close()
    print(f"RDF/cutoff plots saved to {rdf_out}_<solvent>.png")

    print(f"\n=== {args.dump} | salt={args.salt.upper()} | drift removal={'on' if args.drift else 'off'} ===")
    report("density", density, ref.get("density_gcm3"), " g/cm3")

    def report_D(label, D, ref_val):
        report(f"D({label})", D, ref_val, " m2/s")
        if dD is not None:
            report(f"D({label}) +YH", D + dD, ref_val, " m2/s")

    report_D("cation", D_cat, ref.get("D_cation_m2s"))
    report_D("anion", D_an, ref.get("D_anion_m2s"))
    # EC/DMC: PGSE-NMR references (interpolated to this system's x_EC) exist for PF6
    # and FSI only. For OTf, ref.get() returns None and report() just prints the raw
    # number, no (exp ..., err%) tacked on.
    report_D("EC", D_ec, ref.get("D_ec_m2s"))
    report_D("DMC", D_dmc, ref.get("D_dmc_m2s"))

    if dD is not None:
        print(f"\nYeh-Hummer: T = {T_K:.2f} K, eta = {eta_Pas*1e3:.3f} mPa s, "
              f"L = {L_A:.2f} A (NVT box), shift = +{dD:.3e} m2/s (same for every species)")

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