#!/usr/bin/env python3
"""
msd_loglog.py -- log-log MSD diagnostics: local slope d(ln MSD)/d(ln t) vs
time, and per-particle D spread within a single run. Answers two questions
baseline.py's single fitted D can't:

  (a) Is the fit window [--start-lag, --end-lag-frac] actually in the diffusive
      regime (slope ~ 1), or partly sub-diffusive (caging, slope < 1) or
      still ballistic (slope ~ 2)?
  (b) How much of your run-to-run D noise is just explained by having few
      independent ions to average over? Fits D separately for every ion
      and reports the spread -- if it's comparable in size to your
      seed-to-seed spread, ion count (not the fit window, not the
      algorithm) is the bottleneck.

Shares trajectory-loading, MSD machinery and the fit window with baseline.py
via md_common.py, so both scripts compute MSD identically.

Fit window: --start-lag is an absolute lag time in ns, --end-lag-frac is a
fraction of the MSD curve length.

Usage:
    python msd_loglog.py dump.lammpstrj --data data.lammps \
        --cation-sel "type Li" --anion-sel "type P" \
        --ec-sel "type 6" --dmc-sel "type 4" --start-lag 2 --end-lag-frac 0.4

--ec-sel/--dmc-sel (optional) select one atom unique to each EC/DMC molecule
(same convention as baseline.py). If given, a SECOND figure with the same
log-log MSD / local-slope panels for EC and DMC is written to
<out stem>_solvent.png; the ion figure is unchanged.
"""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from md_common import load_trajectory, compute_msd, fit_D, window_indices, add_window_args


def local_slope(t, msd, n_points=60, min_frac=0.01):
    """Local log-log slope d(ln MSD)/d(ln t) via a sliding linear fit in
    log-log space over `n_points` neighbouring samples. Slope ~2 = ballistic
    (short time), ~1 = diffusive, <1 = sub-diffusive/caged. The first
    min_frac of frames is skipped (t~0, log undefined / dominated by
    single-step noise)."""
    n = len(msd)
    i0 = max(1, int(min_frac * n))
    log_t = np.log(t[i0:])
    log_msd = np.log(np.clip(msd[i0:], 1e-12, None))
    half = n_points // 2
    slopes, t_mid = [], []
    for i in range(half, len(log_t) - half):
        s, _ = np.polyfit(log_t[i - half:i + half], log_msd[i - half:i + half], 1)
        slopes.append(s)
        t_mid.append(t[i0 + i])
    return np.array(t_mid), np.array(slopes)


def per_particle_D(t, msd_by_particle, start_lag_ns, end_lag_frac):
    """Fit D individually for every particle in the group, over the same
    window used for the ensemble D, so we can see how much D varies ion to
    ion WITHIN ONE run -- not just seed to seed."""
    n_atoms = msd_by_particle.shape[1]
    D = np.empty(n_atoms)
    for a in range(n_atoms):
        D[a] = fit_D(t, msd_by_particle[:, a], start_lag_ns, end_lag_frac)
    return D


def summarize_window(slope_t, slope_v, lo_ps, hi_ps, tol=0.1):
    in_window = (slope_t >= lo_ps) & (slope_t <= hi_ps)
    if not in_window.any():
        print("  (no local-slope samples fall inside the fit window -- widen n_points or the window)")
        return
    s = slope_v[in_window]
    frac_diffusive = np.mean(np.abs(s - 1.0) <= tol)
    print(f"  slope over fit window [{lo_ps/1e3:.2f}, {hi_ps/1e3:.2f}] ns: "
          f"mean={s.mean():.3f}, min={s.min():.3f}, max={s.max():.3f}")
    print(f"  fraction of window within +/-{tol:.2f} of slope=1 (diffusive): {100*frac_diffusive:.0f}%")
    if frac_diffusive < 0.8:
        print("  -> window is NOT cleanly diffusive; consider shifting fit bounds later in the curve")


def report_particle_spread(D_i, label):
    mean, std = D_i.mean(), D_i.std(ddof=1)
    sem = std / np.sqrt(len(D_i))
    cv = 100 * std / abs(mean) if mean != 0 else float("nan")
    print(f"  per-particle D ({label}): n={len(D_i)}, mean={mean:.4e} m2/s, std={std:.4e}, "
          f"sem={sem:.4e}, CV={cv:.1f}%")
    print("  -> compare this within-run, across-ion CV to your across-seed CV: "
          "similar magnitude implicates ion count, not the seed itself")


def loglog_figure(groups, args, out):
    """One column per (label, AtomGroup): log-log MSD with reference slopes and
    the fit window on top, local slope below. Prints the window summary and the
    per-particle D spread for each group."""
    fig, axes = plt.subplots(2, len(groups), figsize=(5 * len(groups), 7), squeeze=False)
    for col, (label, group) in enumerate(groups):
        t, msd, msd_by_particle = compute_msd(group, args.dt_ps)
        n0, n1 = window_indices(t, args.start_lag, args.end_lag_frac)
        win_lo, win_hi = t[n0], t[n1 - 1]
        D = fit_D(t, msd, args.start_lag, args.end_lag_frac)

        print(f"\n=== {label} (n={len(group)}) ===")
        print(f"  D (ensemble, window {win_lo/1e3:.2f}-{win_hi/1e3:.2f} ns) = {D:.4e} m2/s")

        # log-log MSD + reference slopes
        ax = axes[0, col]
        i0 = max(1, int(0.01 * len(t)))
        ax.plot(t[i0:], msd[i0:], label="MSD")
        ref_t = np.array([t[i0], t[-1]])
        ax.plot(ref_t, msd[i0] * (ref_t / ref_t[0]) ** 1, "k--", lw=1, label="slope = 1 (diffusive)")
        ax.plot(ref_t, msd[i0] * (ref_t / ref_t[0]) ** 2, "k:", lw=1, label="slope = 2 (ballistic)")
        ax.axvspan(win_lo, win_hi, color="orange", alpha=0.15, label="fit window")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("t / ps"); ax.set_ylabel("MSD / A^2"); ax.set_title(f"{label}: log-log MSD")
        ax.legend(fontsize=7)

        # local slope vs t
        t_mid, slopes = local_slope(t, msd, n_points=args.n_slope_points)
        ax2 = axes[1, col]
        ax2.plot(t_mid, slopes)
        ax2.axhline(1.0, color="k", ls="--", lw=1)
        ax2.axvspan(win_lo, win_hi, color="orange", alpha=0.15)
        ax2.set_xlabel("t / ps"); ax2.set_ylabel("local d(ln MSD)/d(ln t)"); ax2.set_title(f"{label}: local slope")
        ax2.set_ylim(0, 2.2)

        summarize_window(t_mid, slopes, win_lo, win_hi)

        # per-particle D spread -- how much noise comes from having few particles
        D_i = per_particle_D(t, msd_by_particle, args.start_lag, args.end_lag_frac)
        report_particle_spread(D_i, label)

    fig.tight_layout()
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print(f"\nPlot saved to {out}")


def main():
    ap = argparse.ArgumentParser(description="Log-log MSD slope diagnostics + per-particle D spread.")
    ap.add_argument("dump", help="LAMMPS dump/trajectory file")
    ap.add_argument("--data", required=True, help="LAMMPS data file")
    ap.add_argument("--cation-sel", required=True, help='MDAnalysis selection for the cation, e.g. "type Li"')
    ap.add_argument("--anion-sel", required=True, help='MDAnalysis selection for one representative anion atom')
    ap.add_argument("--ec-sel", default=None, help='optional: one atom unique to each EC molecule, e.g. "type 6" (adds the EC panel in the solvent figure)')
    ap.add_argument("--dmc-sel", default=None, help='optional: one atom unique to each DMC molecule, e.g. "type 4" (adds the DMC panel in the solvent figure)')
    ap.add_argument("--dt-ps", type=float, default=1.0, help="time between dumped frames, in ps")
    ap.add_argument("--start-step", type=int, default=0, help="skip frames before this LAMMPS step (drop equilibration)")
    ap.add_argument("--dedupe", action="store_true", help="remove duplicate TIMESTEP blocks first (restart overlap)")
    ap.add_argument("--stride", type=int, default=1, help="stride the trajectory by this factor (default 1 = no stride)")
    add_window_args(ap)
    ap.add_argument("--n-slope-points", type=int, default=60, help="window size (frames) for the local log-log slope fit")
    ap.add_argument("--out", default="msd_loglog.png")
    args = ap.parse_args()

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step, dt_ps = args.dt_ps, stride=args.stride
    )

    loglog_figure([("cation", cations), ("anion", anions)], args, args.out)

    if args.ec_sel or args.dmc_sel:
        solvents = []
        for label, sel in (("EC", args.ec_sel), ("DMC", args.dmc_sel)):
            if sel:
                g = u.select_atoms(sel)
                if len(g) == 0:
                    raise SystemExit(f"--{label.lower()}-sel matched no atoms")
                solvents.append((label, g))
        out_s = str(Path(args.out).with_name(Path(args.out).stem + "_solvent" + Path(args.out).suffix))
        loglog_figure(solvents, args, out_s)


if __name__ == "__main__":
    main()