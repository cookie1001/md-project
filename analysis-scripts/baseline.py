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
        --ec-sel "type 6" --dmc-sel "type 4" --o-sel "type 2" [--drift] \
        [--start-lag 2] [--end-lag-frac 0.4]

Fit window for D: --start-lag is an ABSOLUTE lag time in ns (clears the
ballistic/caged regime), --end-lag-frac is a FRACTION of the MSD curve length
(the long-lag tail is noisy). Defaults: 2 ns and 0.4.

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

EC fraction in the Li+ shell: f_EC = CN(EC)/(CN(EC)+CN(DMC)) is printed for both the
specific-atom and whole-molecule runs, with the bulk fraction x_EC (from the numbers of EC
and DMC molecules), the enrichment f_EC/x_EC, and -- when reference_data.json has
coordination_ec and coordination_dmc -- the experiment-derived fraction. This ratio is less
sensitive to cutoff and concentration than the absolute CNs. Every CN line also states the
cutoff it was computed with.

Cutoff bin width (optional): the solvation cutoffs are the first troughs of the Li-X g(r), which
uses 100 bins over 0-10 A by default (0.1 A steps, so a cutoff can only move in 0.1 A increments).
--rdf-nbins N is passed straight to solvation_analysis as the RDF bin count (e.g. 500 = 0.02 A).
Nothing else changes: solvation_analysis' own kernel still finds the trough and the CN is still
counted from raw distances within it. Its smoothing is a Gaussian of fixed std 1.1 BINS, so it
narrows with finer bins; check the cutoffs and g(r) plots, especially the sparse Li-anion RDF.
Applies to both solvation_analysis runs. --plot-trough (optional) also saves, per solvent,
solvation_analysis' own diagnostic plot of the specific-atom run (raw RDF, the smoothed RDF its trough
finder actually searched, all peaks/troughs found) with the chosen cutoff marked.

Whole-molecule comparison (extra section): solvation_analysis is run a SECOND time with
every atom of each coordinating molecule (byres on --ec-sel/--dmc-sel/--anion-sel) in the
solvent group instead of just the specific coordinating atoms. Cutoffs, CNs and Li-X g(r)
are printed/plotted side by side with the specific-atom run. If the two agree, the chosen
atom captures the shell; if the whole-molecule RDF peaks earlier/higher or gives a larger
CN, other atoms of the molecule contribute to Li+ contacts. Note the whole-molecule RDF is
atom-atom (Li to every atom of the molecule), not a centre-of-mass RDF.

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
changes the MSD/D values only; densities, RDFs and solvation analysis see the
same rigid shift, which leaves every distance and volume unchanged.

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

from md_common import (load_trajectory, compute_msd, fit_D, density_gcm3, report,
                       window_indices, add_window_args)

KB = 1.380649e-23        # J/K
XI_CUBIC = 2.837297      # Yeh-Hummer constant, cubic periodic box

RDF_RANGE_A = 10.0       # Li-X g(r) range (A)
RDF_NBINS_DEFAULT = 100  # 0.1 A bins, the original behaviour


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
    ap.add_argument("--dt-ps", type=float, default=1.0, help="time between analysed frames, in ps. Set to dump frequency * timestep in lammps * stride (e.g. 2.0 for dump every 1000 steps at 2 fs, with stride=1)")
    ap.add_argument("--start-step", type=int, default=0, help="skip frames before this LAMMPS step (drop equilibration)")
    ap.add_argument("--dedupe", action="store_true", help="remove duplicate TIMESTEP blocks first (restart overlap)")
    add_window_args(ap)
    ap.add_argument("--drift", action="store_true",
                    help="remove whole-system centre-of-mass drift from every frame before computing MSDs (needs unwrapped coordinates)")
    ap.add_argument("--stride", type=int, default=1, help="stride for frames to load into memory (default 1 = all frames)")
    ap.add_argument("--rdf-nbins", type=int, default=RDF_NBINS_DEFAULT,
                    help=f"number of bins for the Li-X g(r) used to find the solvation cutoffs, over 0-{RDF_RANGE_A:g} A "
                         f"(default {RDF_NBINS_DEFAULT} = 0.1 A bins). Passed straight to solvation_analysis; a larger value "
                         f"(e.g. 500 = 0.02 A) removes the 0.1 A steps in the cutoff")
    ap.add_argument("--cutoff-max", type=float, default=4.0,
                    help="upper edge (A) of the first-trough search for the solvation cutoffs; the search runs over "
                         "1.5 A to this value (default 4.0 = solvation_analysis' own default). Use the same value as "
                         "analyse_run.py (5 for the report) so every CN follows one rule")
    ap.add_argument("--plot-trough", action="store_true",
                    help="also save solvation_analysis' own trough-finding diagnostic plot per solvent (raw RDF, the smoothed RDF "
                         "it searched, peaks/troughs, chosen cutoff) as <out>_rdf_trough_<solvent>.png")
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="msd.png")
    args = ap.parse_args()

    ref = json.load(open(args.ref))[args.salt]

    if args.rdf_nbins < 20:
        raise SystemExit(f"--rdf-nbins must be >= 20, got {args.rdf_nbins}")
    rdf_init_kwargs = {"norm": "rdf", "range": (0.0, RDF_RANGE_A), "nbins": args.rdf_nbins}
    print(f"RDF bins for cutoffs: {args.rdf_nbins} over 0-{RDF_RANGE_A:g} A ({RDF_RANGE_A / args.rdf_nbins:.3f} A/bin)")
    print(f"Cutoff trough search: 1.5-{args.cutoff_max:g} A (fallback 3.0 A = trough NOT found)")

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step,
        dt_ps=args.dt_ps,
        stride=args.stride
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
    # The in-memory reader applies the shift to every frame permanently, so the
    # density, RDFs and solvation analysis below also see shifted coordinates.
    # A rigid translation changes no distance or volume, so they are unaffected.
    drift_tf = None
    if args.drift:
        drift_tf = COMDriftRemover(u.atoms)
        # active BEFORE add_transformations: the in-memory reader applies the
        # transformation to every frame once, at the moment it is added
        drift_tf.active = True
        u.trajectory.add_transformations(drift_tf)
        print("COM drift removal: ON (whole-system, mass-weighted)")
    else:
        print("COM drift removal: off")

    t_cat, msd_cat, _ = compute_msd(cations, args.dt_ps)
    t_an, msd_an, _ = compute_msd(anions, args.dt_ps)
    t_ec, msd_ec, _ = compute_msd(ec_atoms, args.dt_ps)
    t_dmc, msd_dmc, _ = compute_msd(dmc_atoms, args.dt_ps)

    if drift_tf is not None:
        drift_tf.active = False

    n0, n1 = window_indices(t_cat, args.start_lag, args.end_lag_frac)
    print(f"D fit window: {t_cat[n0]/1e3:.3f}-{t_cat[n1-1]/1e3:.3f} ns "
          f"(start lag {args.start_lag:g} ns, end = {args.end_lag_frac:g} x {t_cat[-1]/1e3:.3f} ns run)")
    D_cat = fit_D(t_cat, msd_cat, args.start_lag, args.end_lag_frac)
    D_an = fit_D(t_an, msd_an, args.start_lag, args.end_lag_frac)
    D_ec = fit_D(t_ec, msd_ec, args.start_lag, args.end_lag_frac)
    D_dmc = fit_D(t_dmc, msd_dmc, args.start_lag, args.end_lag_frac)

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
        kernel_kwargs={"default": 3.0, "failure_behavior": "warn", "cutoff_region": (1.5, args.cutoff_max)},
        rdf_init_kwargs=dict(rdf_init_kwargs),
    )
    solute.run()

    # EC fraction in the shell (robust solvation target) -- bulk fraction from molecule counts
    x_ec_bulk = len(ec_atoms) / (len(ec_atoms) + len(dmc_atoms))
    ref_ec, ref_dmc = ref.get("coordination_ec"), ref.get("coordination_dmc")
    ref_frac = ref_ec / (ref_ec + ref_dmc) if ref_ec and ref_dmc else None

    def report_ec_fraction(tag, cn, radii):
        tot = cn["EC"] + cn["DMC"]
        if tot <= 0:
            print(f"EC fraction in shell [{tag}]: no EC/DMC in the shell")
            return
        f = cn["EC"] / tot
        print(f"EC fraction in shell [{tag}] = EC/(EC+DMC); cutoffs EC {radii['EC']:.2f} A, "
              f"DMC {radii['DMC']:.2f} A; bulk x_EC = {x_ec_bulk:.3f}, enrichment {f / x_ec_bulk:.2f}x")
        report("f_EC(shell)", f, ref_frac, "")
        if ref_frac is not None:
            print(f"{'':>12s}  abs diff vs exp-derived: {f - ref_frac:+.3f}")

    print("\n=== Li+ first solvation shell (solvation_analysis) ===")
    coord = solute.coordination.coordination_numbers
    total_N = sum(coord.values())
    # NOTE: for the multi-atom anion group, check whether solvation_analysis counts
    # coordinating atoms or distinct anions in CN (EC/DMC are unaffected: one carbonyl
    # O per molecule, so atoms == molecules).
    for name, n in coord.items():
        print(f"{name:>8s}: cutoff {solute.radii[name]:.2f} A ({site[name]})")
        report(f"CN({name})@{solute.radii[name]:.2f}A", n, ref.get(f"coordination_{name.lower()}"), "")
    print(f"{'total':>8s}: N = {total_N:.3f}")
    report_ec_fraction("specific atoms", coord, solute.radii)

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

    if args.plot_trough:
        from solvation_analysis.rdf_parser import plot_scipy_find_peaks_troughs
        for name in solute.solvents:
            bins, g = solute.rdf_data["Li"][name]
            fig, ax = plot_scipy_find_peaks_troughs(bins, g)
            ax.axvline(solute.radii[name], color="k", ls="--", label=f"cutoff = {solute.radii[name]:.2f} A")
            ax.set_title(f"Li-{name}: RDF as searched for the trough")
            ax.legend()
            fig.tight_layout()
            fig.savefig(f"{rdf_out}_trough_{name}.png", dpi=140)
            plt.close(fig)
        print(f"Trough-finding diagnostics saved to {rdf_out}_trough_<solvent>.png")

    # --- whole-molecule vs specific-atom comparison ---
    # Same solvation_analysis run, but with every atom of each coordinating molecule in the
    # solvent group. Similar cutoffs/CNs/RDFs => the chosen coordinating atom captures the shell.
    ec_mol = u.select_atoms(f"byres ({args.ec_sel})")
    dmc_mol = u.select_atoms(f"byres ({args.dmc_sel})")
    anion_mol = u.select_atoms(f"byres ({args.anion_sel})")
    solute_mol = Solute.from_atoms(
        cations,
        {"EC": ec_mol, "DMC": dmc_mol, anion_label: anion_mol},
        solute_name="Li",
        kernel_kwargs={"default": 3.0, "failure_behavior": "warn", "cutoff_region": (1.5, args.cutoff_max)},
        rdf_init_kwargs=dict(rdf_init_kwargs),
    )
    solute_mol.run()
    coord_mol = solute_mol.coordination.coordination_numbers

    ca = solute_mol.coordination.coordinating_atoms        # fraction of in-cutoff atoms by (solvent, atom type)
    print("\nCoordinating atom types (whole-molecule shells; fraction of solvent atoms inside the cutoff):")
    for (solv, atype), frac in ca["fraction"].items():
        print(f"  {solv:6s} type {atype:>3s}  {frac:.3f}")

    print("\n=== Whole-molecule vs specific-atom Li+ coordination (solvation_analysis) ===")
    print(f"{'':>8s} {'cutoff atom':>12s} {'cutoff mol':>11s} {'CN atom':>9s} {'CN mol':>8s}")
    for name in coord:
        print(f"{name:>8s} {solute.radii[name]:12.2f} {solute_mol.radii[name]:11.2f} "
              f"{coord[name]:9.3f} {coord_mol[name]:8.3f}")
    print(f"{'total':>8s} {'':>12s} {'':>11s} {total_N:9.3f} {sum(coord_mol.values()):8.3f}")
    report_ec_fraction("whole molecule", coord_mol, solute_mol.radii)

    names = list(solute.solvents)
    fig, axes = plt.subplots(1, len(names), figsize=(4.6 * len(names), 3.6), squeeze=False)
    for ax, name in zip(axes[0], names):
        b1, g1 = solute.rdf_data["Li"][name]
        b2, g2 = solute_mol.rdf_data["Li"][name]
        ax.plot(b1, g1, label=f"{site[name]} (cut {solute.radii[name]:.2f} A)")
        ax.plot(b2, g2, label=f"whole molecule (cut {solute_mol.radii[name]:.2f} A)")
        ax.axvline(solute.radii[name], color="C0", ls="--", lw=0.8)
        ax.axvline(solute_mol.radii[name], color="C1", ls="--", lw=0.8)
        ax.axhline(1.0, color="k", ls=":", lw=0.8)
        ax.set_xlabel("r / A"); ax.set_ylabel("g(r)"); ax.set_title(f"Li-{name}")
        ax.legend(fontsize=7)
    fig.tight_layout()
    cmp_out = str(Path(args.out).with_name(Path(args.out).stem + "_rdf_compare.png"))
    fig.savefig(cmp_out, dpi=140)
    plt.close(fig)
    print(f"Atom vs whole-molecule RDF comparison saved to {cmp_out}")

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
    plt.axvspan(t_cat[n0], t_cat[n1 - 1], color="orange", alpha=0.12, label="fit window")
    plt.xlabel("time / ps"); plt.ylabel("MSD / A^2"); plt.legend(); plt.tight_layout()
    plt.savefig(args.out, dpi=140)
    print(f"\nMSD plot saved to {args.out}")


if __name__ == "__main__":
    main()