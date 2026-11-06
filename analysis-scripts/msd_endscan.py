#!/usr/bin/env python3
"""
msd_endscan.py -- sensitivity of D(cation) and D(anion) to where the MSD fit
window ENDS, with the fit start held constant.

Computes the MSD once (same machinery as baseline.py, via md_common.py),
then refits MSD = 6*D*t from --start-lag (absolute, ns) to a series of
end-lag fractions. If D has plateaued, the fit window is in the diffusive
regime; if it keeps drifting, it isn't (or the long-lag tail is just noise).

End fractions are fractions of the full MSD curve, exactly as --end-lag-frac
in baseline.py, so a row here with the same start lag and end fraction
reproduces baseline.py's fit.

Usage:
    python msd_endscan.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type Li" --anion-sel "type P" --dt-ps 2.0 \
        --start-lag 2 --end-lag-fracs 0.3 0.4 0.5 0.6 0.7 0.8 0.9 \
        --ec-sel "type 6" --dmc-sel "type 4"

--ec-sel/--dmc-sel (optional) add EC and DMC: a second table plus a separate
figure <out stem>_solvent.png, using D_ec_m2s / D_dmc_m2s from the JSON when
present (PF6 and FSI).
"""
import argparse, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from md_common import load_trajectory, compute_msd, fit_D, report


def scan_table(species, end_fracs, start_lag_ns, t_total_ns):
    """species: list of (name, t, msd, ref_D or None). Prints one table (D and
    err% per species) and the spread across windows; returns {name: D array}."""
    t_end_ns = end_fracs * t_total_ns
    Ds = {n: np.array([fit_D(t, msd, start_lag_ns, ef) for ef in end_fracs]) for n, t, msd, _ in species}

    head = f"{'end_frac':>8s} {'end/ns':>8s} {'win/ns':>7s}"
    for n, *_ in species:
        head += f" {'D(' + n + ') m2/s':>16s} {'err%':>8s}"
    print(head)
    for k, (ef, te) in enumerate(zip(end_fracs, t_end_ns)):
        row = f"{ef:8.3f} {te:8.2f} {te - start_lag_ns:7.2f}"
        for n, _, _, ref in species:
            d = Ds[n][k]
            e = f"{100 * (d - ref) / ref:+8.2f}" if ref else f"{'--':>8s}"
            row += f" {d:16.4e} {e}"
        print(row)

    print("\nSpread across the scanned windows (max-min relative to mean; small = stable):")
    for n, *_ in species:
        D = Ds[n]
        print(f"{'D(' + n + ')':>12s}: mean {D.mean():.4e} m2/s, range {100 * (D.max() - D.min()) / D.mean():.1f}%")
    for n, _, _, ref in species:
        if ref:
            report(f"ref {n}", ref, None, " m2/s")
    return Ds, t_end_ns, start_lag_ns


def scan_plot(species, Ds, t_end_ns, t_start_ns, out):
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for n, _, _, ref in species:
        line, = ax.plot(t_end_ns, Ds[n], "o-", label=n)
        if ref:
            ax.axhline(ref, color=line.get_color(), ls="--", lw=0.8, label=f"{n} ref")
    ax.set_xlabel(f"fit window end / ns (start lag fixed at {t_start_ns:.2f} ns)")
    ax.set_ylabel("D / m$^2$ s$^{-1}$")
    ax.legend(fontsize=7); fig.tight_layout()
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print(f"Plot saved to {out}")


def main():
    ap = argparse.ArgumentParser(description="D(cation)/D(anion)[/D(EC)/D(DMC)] vs MSD fit-window end fraction (fixed start lag).")
    ap.add_argument("dump", help="LAMMPS dump/trajectory file")
    ap.add_argument("--data", required=True, help="LAMMPS data file (topology: types, masses, molecule ids)")
    ap.add_argument("--salt", required=True, choices=["otf", "fsi", "pf6"])
    ap.add_argument("--cation-sel", required=True, help='MDAnalysis selection for the cation, e.g. "type Li"')
    ap.add_argument("--anion-sel", required=True, help="MDAnalysis selection for one representative anion atom (used for MSD)")
    ap.add_argument("--ec-sel", default=None, help='optional: one atom unique to each EC molecule, e.g. "type 6"; adds EC to the scan')
    ap.add_argument("--dmc-sel", default=None, help='optional: one atom unique to each DMC molecule, e.g. "type 4"; adds DMC to the scan')
    ap.add_argument("--dt-ps", type=float, default=1.0, help="time between dumped frames, in ps (2.0 for dump every 1000 steps at 2 fs)")
    ap.add_argument("--start-step", type=int, default=0, help="skip frames before this LAMMPS step (drop equilibration)")
    ap.add_argument("--dedupe", action="store_true", help="remove duplicate TIMESTEP blocks first (restart overlap)")
    ap.add_argument("--start-lag", type=float, default=2.0, help="constant fit start as an absolute lag time in ns (default 2.0)")
    ap.add_argument("--end-lag-fracs", type=float, nargs="+", default=None,
                    help="fit end fractions (of the MSD curve length) to scan (default: 0.2 ... 0.95 in steps of 0.05)")
    ap.add_argument("--stride", type=int, default=1, help="stride the trajectory by this factor (default 1 = no stride)")
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="msd_endscan.png")
    args = ap.parse_args()

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step, dt_ps = args.dt_ps, stride=args.stride
    )

    t_cat, msd_cat, _ = compute_msd(cations, args.dt_ps)
    t_an, msd_an, _ = compute_msd(anions, args.dt_ps)
    t_total_ns = t_cat[-1] * 1e-3

    if args.end_lag_fracs is None:
        end_fracs = np.arange(0.2, 0.951, 0.05)
    else:
        end_fracs = np.array(sorted(args.end_lag_fracs))
    # keep only end fractions that leave a usable window (>= 10 points) after the start lag
    n = len(t_cat)
    n0 = int(np.searchsorted(t_cat, args.start_lag * 1e3 - 1e-6))
    end_fracs = end_fracs[(end_fracs * n).astype(int) - n0 >= 10]
    if len(end_fracs) == 0:
        raise SystemExit(f"No end fraction leaves a usable window after --start-lag {args.start_lag:g} ns "
                         f"(MSD length {t_total_ns:.2f} ns).")

    ref = json.load(open(args.ref))[args.salt]
    ions = [("cation", t_cat, msd_cat, ref.get("D_cation_m2s")),
            ("anion", t_an, msd_an, ref.get("D_anion_m2s"))]

    print(f"\n=== {args.dump} | salt={args.salt.upper()} | MSD length {t_total_ns:.2f} ns | fit start lag {args.start_lag:g} ns ===")
    Ds, t_end_ns, t_start_ns = scan_table(ions, end_fracs, args.start_lag, t_total_ns)
    scan_plot(ions, Ds, t_end_ns, t_start_ns, args.out)

    # EC / DMC: separate table and figure (<out stem>_solvent<suffix>). Reference
    # D_ec_m2s / D_dmc_m2s exist in the JSON for PF6 and FSI only; OTf prints raw D.
    solv = []
    for name, sel, key in (("EC", args.ec_sel, "D_ec_m2s"), ("DMC", args.dmc_sel, "D_dmc_m2s")):
        if sel:
            g = u.select_atoms(sel)
            if len(g) == 0:
                raise SystemExit(f"--{name.lower()}-sel matched no atoms")
            t, msd, _ = compute_msd(g, args.dt_ps)
            solv.append((name, t, msd, ref.get(key)))
    if solv:
        print(f"\n=== solvents (EC/DMC) | same windows ===")
        Ds_s, t_end_s, t_start_s = scan_table(solv, end_fracs, args.start_lag, solv[0][1][-1] * 1e-3)
        out_s = str(Path(args.out).with_name(Path(args.out).stem + "_solvent" + Path(args.out).suffix))
        scan_plot(solv, Ds_s, t_end_s, t_start_s, out_s)


if __name__ == "__main__":
    main()