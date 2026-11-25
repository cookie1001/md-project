#!/usr/bin/env python3
"""
bootstrap_msd.py -- uncertainty on the self-diffusion coefficients (cation, anion,
EC, DMC) from a single LAMMPS trajectory, built on md_common.py so the MSD and
fit window are identical to baseline.py.

    statistical : bootstrap over PARTICLES (ions / molecules resampled with
                  replacement; same fit window every time)
    systematic  : spread of D over a grid of fit windows (start lag x end frac)

Usage (same selection/loading args as baseline.py):
    python bootstrap_msd.py dump.lammpstrj --data data.lammps \
        --cation-sel "type 9" --anion-sel "type 7" \
        --ec-sel "type 6" --dmc-sel "type 4" \
        [--start-lag 2] [--end-lag-frac 0.4] [--n-boot 5000] [--drift] \
        [--json err.json] [--out boot.png]

Fit window: --start-lag (absolute, ns) and --end-lag-frac (fraction of the MSD
curve), exactly as in md_common. The window grid for the systematic term defaults
to start = start-lag x (0.5, 1, 1.5) and end = end-lag-frac + (-0.1, 0, +0.1);
override with --start-scan "1,2,3" (ns) and --end-scan "0.3,0.4,0.5".

Why the bootstrap is cheap: the fit is an OLS slope, which is linear in the MSD
curve, so the slope of a particle-averaged MSD equals the average of the
per-particle slopes. We fit each particle's time-origin-averaged MSD once and
bootstrap those P numbers; no refitting or curve resampling is needed.

Caveats: ions/molecules in one box are not strictly independent (momentum
conservation, ion pairing, hydrodynamics), so the bootstrap is a lower bound on
the true statistical error, and with only ~20 ions the cation/anion intervals
are wide and skewed -- compare ci95 with the sd. Total = stat and syst in
quadrature, for use as a rough noise estimate per evaluation.
"""
import argparse, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from md_common import load_trajectory, compute_msd, window_indices, add_window_args

A2PS_TO_M2S = 1e-20 / 1e-12 / 6.0    # slope (A^2/ps) -> D (m^2/s); same as md_common.fit_D


def particle_D(t, msd_p, n0, n1):
    """Per-particle D (m^2/s) from the OLS slope over [n0, n1).
    msd_p: (n_frames, n_particles) as returned by compute_msd."""
    tc = t[n0:n1] - t[n0:n1].mean()
    w = tc / (tc ** 2).sum()                       # OLS slope weights
    return (w @ msd_p[n0:n1]) * A2PS_TO_M2S


def analyse(t, msd_p, start_lag, end_frac, starts, ends, n_boot, rng):
    n0, n1 = window_indices(t, start_lag, end_frac)
    Dp = particle_D(t, msd_p, n0, n1)
    D = Dp.mean()                                  # == md_common.fit_D on the mean MSD

    P = len(Dp)
    Db = Dp[rng.integers(0, P, size=(n_boot, P))].mean(1)

    grid = []
    for s in starts:
        for e in ends:
            try:
                a, b = window_indices(t, s, e)
            except SystemExit:                     # window empty / too short: skip
                continue
            grid.append(particle_D(t, msd_p, a, b).mean())
    grid = np.array(grid)

    stat = Db.std(ddof=1)
    syst = grid.std(ddof=1) if len(grid) > 1 else np.nan
    return {
        "D": float(D), "n_particles": int(P),
        "stat_sd": float(stat),
        "stat_ci95": [float(np.percentile(Db, 2.5)), float(np.percentile(Db, 97.5))],
        "syst_sd": float(syst),
        "syst_halfrange": float(0.5 * (grid.max() - grid.min())) if len(grid) else np.nan,
        "n_windows": int(len(grid)),
        "total_sd": float(np.hypot(stat, syst)) if np.isfinite(syst) else float(stat),
        "window_ns": [float(t[n0] / 1e3), float(t[n1 - 1] / 1e3)],
    }, Db


def parse_list(s):
    return [float(x) for x in s.split(",")]


def main():
    ap = argparse.ArgumentParser(description="Bootstrap + fit-window uncertainty on self-diffusion D.")
    ap.add_argument("dump")
    ap.add_argument("--data", required=True)
    ap.add_argument("--cation-sel", required=True)
    ap.add_argument("--anion-sel", required=True)
    ap.add_argument("--ec-sel", required=True)
    ap.add_argument("--dmc-sel", required=True)
    ap.add_argument("--dt-ps", type=float, default=1.0,
                    help="time between ANALYSED frames in ps, i.e. dump interval x --stride")
    ap.add_argument("--start-step", type=int, default=0)
    ap.add_argument("--dedupe", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    add_window_args(ap)
    ap.add_argument("--start-scan", type=parse_list, default=None,
                    help='start lags (ns) for the systematic grid, e.g. "1,2,3"')
    ap.add_argument("--end-scan", type=parse_list, default=None,
                    help='end fractions for the systematic grid, e.g. "0.3,0.4,0.5"')
    ap.add_argument("--n-boot", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--drift", action="store_true",
                    help="remove whole-system COM drift before the MSDs (as baseline.py)")
    ap.add_argument("--json", default=None, help="write results to this JSON file")
    ap.add_argument("--out", default="boot.png")
    args = ap.parse_args()

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step,
        dt_ps=args.dt_ps, stride=args.stride)
    groups = {"cation": cations, "anion": anions,
              "EC": u.select_atoms(args.ec_sel), "DMC": u.select_atoms(args.dmc_sel)}
    if len(groups["EC"]) == 0 or len(groups["DMC"]) == 0:
        raise SystemExit("--ec-sel/--dmc-sel matched no atoms.")

    drift_tf = None
    if args.drift:
        from baseline import COMDriftRemover        # lazy: pulls in solvation_analysis
        drift_tf = COMDriftRemover(u.atoms)
        # active BEFORE add_transformations: the in-memory reader applies the
        # transformation to every frame once, at the moment it is added
        drift_tf.active = True
        u.trajectory.add_transformations(drift_tf)
        print("COM drift removal: ON")

    # --dt-ps is taken as the spacing of the frames actually analysed (dump interval
    # x stride), the same convention as baseline.py: dump every 2 ps, --stride 5
    # -> pass --dt-ps 10.
    msd_p, t = {}, None
    for name, g in groups.items():
        t, _, msd_p[name] = compute_msd(g, args.dt_ps)
    if drift_tf is not None:
        drift_tf.active = False

    sl, ef = args.start_lag, args.end_lag_frac
    starts = args.start_scan or [sl * m for m in (0.5, 1.0, 1.5)]
    ends = args.end_scan or [e for e in (ef - 0.1, ef, ef + 0.1) if 0.0 < e <= 1.0]

    rng = np.random.default_rng(args.seed)
    res, boots = {}, {}
    print(f"\n=== {args.dump} | bootstrap over particles (B={args.n_boot}) "
          f"+ window grid | window {sl:g} ns - {ef:g} x curve ===")
    print(f"{'':>8s} {'N':>4s} {'D / m2/s':>11s} {'stat sd':>10s} {'(%)':>6s} "
          f"{'syst sd':>10s} {'(%)':>6s} {'total sd':>10s} {'(%)':>6s}   ci95 (stat)")
    for name in groups:
        r, Db = analyse(t, msd_p[name], sl, ef, starts, ends, args.n_boot, rng)
        res[name], boots[name] = r, Db
        pc = lambda x: 100 * x / r["D"]
        print(f"{name:>8s} {r['n_particles']:4d} {r['D']:11.4e} "
              f"{r['stat_sd']:10.2e} {pc(r['stat_sd']):6.1f} "
              f"{r['syst_sd']:10.2e} {pc(r['syst_sd']):6.1f} "
              f"{r['total_sd']:10.2e} {pc(r['total_sd']):6.1f}   "
              f"[{r['stat_ci95'][0]:.3e}, {r['stat_ci95'][1]:.3e}]")
    r0 = res["cation"]
    print(f"fit window {r0['window_ns'][0]:.3f}-{r0['window_ns'][1]:.3f} ns; "
          f"systematic grid: {r0['n_windows']} windows "
          f"(start {', '.join(f'{s:g}' for s in starts)} ns x end "
          f"{', '.join(f'{e:g}' for e in ends)})")

    if args.json:
        with open(args.json, "w") as f:
            json.dump(res, f, indent=2)
        print(f"Results written to {args.json}")

    fig, axes = plt.subplots(2, 2, figsize=(7, 5.5))
    for ax, name in zip(axes.ravel(), groups):
        r = res[name]
        ax.hist(boots[name], bins=40, color="C0", alpha=0.7)
        ax.axvline(r["D"], color="k", lw=1.2, label="D (full data)")
        for c in r["stat_ci95"]:
            ax.axvline(c, color="C3", ls="--", lw=0.9)
        ax.set_title(f"{name}: {r['D']:.3e} (stat {100*r['stat_sd']/r['D']:.1f}%, "
                     f"syst {100*r['syst_sd']/r['D']:.1f}%)", fontsize=8)
        ax.set_xlabel("D / m$^2$/s"); ax.set_ylabel("bootstrap count")
    axes[0, 0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(args.out, dpi=140)
    plt.close(fig)
    print(f"Bootstrap histograms saved to {args.out}")


if __name__ == "__main__":
    main()