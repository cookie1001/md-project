#!/usr/bin/env python3
"""
msd_endscan.py -- sensitivity of D(cation) and D(anion) to where the MSD fit
window ENDS, with the fit start held constant.

Computes the MSD once (same machinery as baseline.py, via md_common.py),
then refits MSD = 6*D*t over [start_frac, end_frac] for a series of
end_frac values. If D has plateaued, the fit window is in the diffusive
regime; if it keeps drifting, it isn't (or the long-lag tail is just noise).

Fractions are fractions of the full MSD curve, exactly as in fit_D /
baseline.py's --fit-start-frac / --fit-end-frac, so a row here with
end_frac = 0.8 reproduces baseline.py's default fit.

Usage:
    python msd_endscan.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type Li" --anion-sel "type P" --dt-ps 2.0 \
        --start-frac 0.2 --end-fracs 0.3 0.4 0.5 0.6 0.7 0.8 0.9
"""
import argparse, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from md_common import load_trajectory, compute_msd, fit_D, report


def main():
    ap = argparse.ArgumentParser(description="D(cation)/D(anion) vs MSD fit-window end fraction (fixed start).")
    ap.add_argument("dump", help="LAMMPS dump/trajectory file")
    ap.add_argument("--data", required=True, help="LAMMPS data file (topology: types, masses, molecule ids)")
    ap.add_argument("--salt", required=True, choices=["otf", "fsi", "pf6"])
    ap.add_argument("--cation-sel", required=True, help='MDAnalysis selection for the cation, e.g. "type Li"')
    ap.add_argument("--anion-sel", required=True, help="MDAnalysis selection for one representative anion atom (used for MSD)")
    ap.add_argument("--dt-ps", type=float, default=1.0, help="time between dumped frames, in ps (2.0 for dump every 1000 steps at 2 fs)")
    ap.add_argument("--start-step", type=int, default=0, help="skip frames before this LAMMPS step (drop equilibration)")
    ap.add_argument("--dedupe", action="store_true", help="remove duplicate TIMESTEP blocks first (restart overlap)")
    ap.add_argument("--start-frac", type=float, default=0.2, help="constant fit start, fraction of the MSD curve")
    ap.add_argument("--end-fracs", type=float, nargs="+", default=None,
                    help="fit end fractions to scan (default: start+0.1 ... 0.95 in steps of 0.05)")
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="msd_endscan.png")
    args = ap.parse_args()

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step,
    )

    t_cat, msd_cat, _ = compute_msd(cations, args.dt_ps)
    t_an, msd_an, _ = compute_msd(anions, args.dt_ps)
    t_total_ns = t_cat[-1] * 1e-3

    if args.end_fracs is None:
        end_fracs = np.arange(args.start_frac + 0.1, 0.951, 0.05)
    else:
        end_fracs = np.array(sorted(args.end_fracs))
    end_fracs = end_fracs[end_fracs > args.start_frac + 0.02]
    if len(end_fracs) == 0:
        raise SystemExit("No end fractions larger than --start-frac.")

    ref = json.load(open(args.ref))[args.salt]
    ref_cat, ref_an = ref.get("D_cation_m2s"), ref.get("D_anion_m2s")

    D_cat = np.array([fit_D(t_cat, msd_cat, args.start_frac, ef) for ef in end_fracs])
    D_an = np.array([fit_D(t_an, msd_an, args.start_frac, ef) for ef in end_fracs])
    t_end_ns = end_fracs * t_total_ns
    t_start_ns = args.start_frac * t_total_ns

    print(f"\n=== {args.dump} | salt={args.salt.upper()} | MSD length {t_total_ns:.2f} ns | fit start {args.start_frac:g} ({t_start_ns:.2f} ns) ===")
    print(f"{'end_frac':>8s} {'end/ns':>8s} {'win/ns':>7s} {'D(cation) m2/s':>16s} {'err%':>8s} {'D(anion) m2/s':>16s} {'err%':>8s}")
    for ef, te, dc, da in zip(end_fracs, t_end_ns, D_cat, D_an):
        ec = f"{100 * (dc - ref_cat) / ref_cat:+8.2f}" if ref_cat else f"{'--':>8s}"
        ea = f"{100 * (da - ref_an) / ref_an:+8.2f}" if ref_an else f"{'--':>8s}"
        print(f"{ef:8.3f} {te:8.2f} {te - t_start_ns:7.2f} {dc:16.4e} {ec} {da:16.4e} {ea}")

    print("\nSpread across the scanned windows (max-min relative to mean; small = stable):")
    for name, D in (("D(cation)", D_cat), ("D(anion)", D_an)):
        print(f"{name:>12s}: mean {D.mean():.4e} m2/s, range {100 * (D.max() - D.min()) / D.mean():.1f}%")
    if ref_cat:
        report("ref cation", ref_cat, None, " m2/s")
    if ref_an:
        report("ref anion", ref_an, None, " m2/s")

    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    l1, = ax.plot(t_end_ns, D_cat, "o-", label="cation")
    l2, = ax.plot(t_end_ns, D_an, "s-", label="anion")
    if ref_cat:
        ax.axhline(ref_cat, color=l1.get_color(), ls="--", lw=0.8, label="cation ref")
    if ref_an:
        ax.axhline(ref_an, color=l2.get_color(), ls="--", lw=0.8, label="anion ref")
    ax.set_xlabel(f"fit window end / ns (start fixed at {t_start_ns:.2f} ns)")
    ax.set_ylabel("D / m$^2$ s$^{-1}$")
    ax.legend(fontsize=7); fig.tight_layout()
    fig.savefig(args.out, dpi=140)
    print(f"\nPlot saved to {args.out}")


if __name__ == "__main__":
    main()
