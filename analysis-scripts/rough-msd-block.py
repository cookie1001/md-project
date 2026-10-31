#!/usr/bin/env python3
"""
blockavg_msd.py -- block-averaged self-diffusion coefficients with confidence
intervals for cation, anion, EC and DMC, from a LAMMPS trajectory.

Uses md_common.py (same loading, equilibration cut and MSD machinery as
baseline.py), so each block's MSD is computed exactly as in the baseline.

The production trajectory (after --start-step) is split into --nblocks
contiguous blocks of equal length (leftover frames at the end are dropped).
Each block gets its own time-origin-averaged MSD and its own D fit. The
reported D is the mean over blocks, with a Student-t confidence interval:
    D = mean(D_b) +/- t_{(1+conf)/2, n-1} * std(D_b, ddof=1) / sqrt(n)

NOTE: a block of N frames only has lags up to N*dt, so the fit window shrinks
with the block. By default the fit window is the same FRACTION of each block
as baseline.py uses (--fit-start-frac / --fit-end-frac); use --lag-time
LO HI (in ns) to fix an absolute lag window instead. Check the printed log-log slope
(should be ~1 in the diffusive regime) and keep blocks long compared with the
slowest relaxation. Blocks are treated as independent, which is only
approximately true, so the CI is a lower bound on the real uncertainty.

For comparison, the full-run D is printed twice: with baseline.py's fractional
window, and over the same absolute lag window the blocks used.

Usage:
    python blockavg_msd.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type 9" --anion-sel "type 7" \
        --ec-sel "type 6" --dmc-sel "type 4" [--nblocks 5] [--start-step N]

--salt is optional; if given (and reference_data.json is present) the
reference D values are shown. Add --yeh-hummer to also report the
Yeh-Hummer-corrected values ("+YH", needs "viscosity_Pas" for the salt in
reference_data.json):
    D_inf = D_PBC + kB*T*xi / (6*pi*eta*L),   xi = 2.837297 (cubic box)
The YH shift is a constant, so it moves the mean but leaves the CI width
unchanged. Without the flag only uncorrected D is reported.
"""
import argparse, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader

from md_common import load_trajectory, compute_msd, fit_D, report

KB = 1.380649e-23        # J/K
XI_CUBIC = 2.837297      # Yeh-Hummer constant, cubic periodic box


def yeh_hummer_shift(T, eta_Pas, L_m):
    return KB * T * XI_CUBIC / (6.0 * np.pi * eta_Pas * L_m)


def block_msd(u, group, start, stop, dt_ps):
    """MSD of `group` over frames [start, stop) only, computed with md_common.compute_msd.
    compute_msd always runs over a whole trajectory, so the block's coordinates are
    copied into a small in-memory sub-universe holding just `group`."""
    # slice the full array ourselves: MemoryReader.timeseries' `stop` is inclusive in
    # MDAnalysis 2.x but exclusive in 3.x, so numpy slicing keeps the block length unambiguous
    coords = u.trajectory.timeseries(group, order="fac")[start:stop]
    sub = mda.Merge(group)
    sub.load_new(coords, format=MemoryReader, order="fac", dt=dt_ps)
    t, msd, _ = compute_msd(sub.atoms, dt_ps)
    return t, msd


def fit_window(t, msd, n0, n1):
    """D (m^2/s) from md_common.fit_D over lag indices [n0, n1) (fractions 0-1 of the slice)."""
    return fit_D(t[n0:n1], msd[n0:n1], 0.0, 1.0)


def loglog_slope(t, msd, n0, n1):
    n0 = max(n0, 1)  # t = 0 has no logarithm
    return np.polyfit(np.log(t[n0:n1]), np.log(msd[n0:n1]), 1)[0]


def main():
    ap = argparse.ArgumentParser(description="Block-averaged MSD / D with confidence intervals.")
    ap.add_argument("dump", help="LAMMPS dump/trajectory file")
    ap.add_argument("--data", required=True, help="LAMMPS data file")
    ap.add_argument("--salt", choices=["otf", "fsi", "pf6"], default=None,
                    help="optional: look up reference D / viscosity in reference_data.json")
    ap.add_argument("--cation-sel", required=True)
    ap.add_argument("--anion-sel", required=True)
    ap.add_argument("--ec-sel", required=True)
    ap.add_argument("--dmc-sel", required=True)
    ap.add_argument("--nblocks", type=int, default=5)
    ap.add_argument("--conf", type=float, default=0.95, help="confidence level for the CI")
    ap.add_argument("--dt-ps", type=float, default=1.0)
    ap.add_argument("--start-step", type=int, default=0)
    ap.add_argument("--dedupe", action="store_true")
    ap.add_argument("--fit-start-frac", type=float, default=0.2)
    ap.add_argument("--fit-end-frac", type=float, default=0.8)
    ap.add_argument("--lag-time", type=float, nargs=2, metavar=("LO", "HI"), default=None,
                    help="absolute lag window (ns) for the block fits, overriding the fractions; "
                         "HI is capped at the block length")
    ap.add_argument("--yeh-hummer", action="store_true",
                    help="also report Yeh-Hummer finite-size-corrected D (+YH); needs --salt with "
                         "'viscosity_Pas' (and optionally 'target_T_K') in reference_data.json")
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="blockavg_msd.png")
    args = ap.parse_args()

    if args.nblocks < 2:
        raise SystemExit("--nblocks must be at least 2 to get a confidence interval.")

    ref = {}
    if args.salt and Path(args.ref).exists():
        ref = json.load(open(args.ref)).get(args.salt, {})

    u, cations, anions = load_trajectory(
        args.dump, args.data, args.cation_sel, args.anion_sel,
        dedupe=args.dedupe, start_step=args.start_step, dt_ps=args.dt_ps,
    )
    ec_atoms = u.select_atoms(args.ec_sel)
    dmc_atoms = u.select_atoms(args.dmc_sel)
    if len(ec_atoms) == 0 or len(dmc_atoms) == 0:
        raise SystemExit(f"Selection matched no atoms (ec: {len(ec_atoms)}, dmc: {len(dmc_atoms)}).")

    groups = {"cation": cations, "anion": anions, "EC": ec_atoms, "DMC": dmc_atoms}
    ref_keys = {"cation": "D_cation_m2s", "anion": "D_anion_m2s",
                "EC": "D_ec_m2s", "DMC": "D_dmc_m2s"}

    n_frames = len(u.trajectory)
    nb = n_frames // args.nblocks
    if nb < 20:
        raise SystemExit(f"Only {nb} frames per block -- too short for a meaningful MSD fit.")
    dropped = n_frames - nb * args.nblocks
    dt = args.dt_ps
    print(f"{n_frames} frames, {args.nblocks} blocks of {nb} frames = {nb*dt/1000:.3f} ns each"
          + (f" ({dropped} trailing frames dropped)" if dropped else ""))

    # fit window (indices into a block's lag axis)
    if args.lag_time:
        lo, hi = args.lag_time
        if hi * 1000.0 > nb * dt:
            print(f"WARNING: --lag-time HI = {hi} ns exceeds the block length "
                  f"({nb*dt/1000:.3f} ns); capping at the block length.")
        n0, n1 = int(round(lo * 1000.0 / dt)), min(int(round(hi * 1000.0 / dt)), nb)
    else:
        n0, n1 = int(args.fit_start_frac * nb), int(args.fit_end_frac * nb)
    if n1 - n0 < 5:
        raise SystemExit(f"Fit window has only {n1 - n0} points; widen it or use longer blocks.")
    win_lo_ps, win_hi_ps = n0 * dt, n1 * dt
    print(f"Block fit window: {win_lo_ps/1000:.3f}-{win_hi_ps/1000:.3f} ns "
          f"({'absolute' if args.lag_time else 'fractional'})")

    # Yeh-Hummer shift (constant for every species)
    u.trajectory[0]
    L_A = float(np.mean(u.dimensions[:3]))
    T_K = ref.get("target_T_K", 298.15)
    eta = ref.get("viscosity_Pas")
    dD = None
    if args.yeh_hummer:
        if eta is None:
            print("WARNING: --yeh-hummer given but no 'viscosity_Pas' found (check --salt and "
                  "reference_data.json); Yeh-Hummer-corrected D values will not be reported.")
        else:
            dD = yeh_hummer_shift(T_K, eta, L_A * 1e-10)

    tcrit = stats.t.ppf(0.5 + args.conf / 2.0, args.nblocks - 1)
    t_blk = np.arange(nb) * dt

    results = {}
    for name, grp in groups.items():
        print(f"\n--- {name}: {len(grp)} particles ---")
        # per-block MSD and D
        msd_blocks = np.array([block_msd(u, grp, b * nb, (b + 1) * nb, dt)[1]
                               for b in range(args.nblocks)])
        D_b = np.array([fit_window(t_blk, m, n0, n1) for m in msd_blocks])
        mean_D = D_b.mean()
        sem = D_b.std(ddof=1) / np.sqrt(args.nblocks)
        half = tcrit * sem

        # MSD curve statistics across blocks
        msd_mean = msd_blocks.mean(axis=0)
        msd_half = tcrit * msd_blocks.std(axis=0, ddof=1) / np.sqrt(args.nblocks)
        slope = loglog_slope(t_blk, msd_mean, n0, n1)

        # full-run MSD for comparison
        t_full, msd_full, _ = compute_msd(grp, dt)
        D_full_frac = fit_D(t_full, msd_full, args.fit_start_frac, args.fit_end_frac)
        D_full_same = fit_window(t_full, msd_full, n0, n1)

        results[name] = dict(D_b=D_b, mean=mean_D, half=half, msd_blocks=msd_blocks,
                             msd_mean=msd_mean, msd_half=msd_half, t_full=t_full,
                             msd_full=msd_full, D_full_frac=D_full_frac,
                             D_full_same=D_full_same, slope=slope)

        print("D per block (m2/s): " + ", ".join(f"{d:.3e}" for d in D_b))
        ref_val = ref.get(ref_keys[name])
        report(f"D({name})", mean_D, ref_val, " m2/s")
        print(f"{'':>12s}  {args.conf*100:.0f}% CI: +/- {half:.2e} m2/s ({100*half/mean_D:.1f}% of mean), "
              f"block SD {D_b.std(ddof=1):.2e}")
        if dD is not None:
            report(f"D({name}) +YH", mean_D + dD, ref_val, " m2/s")
        print(f"{'':>12s}  full run, baseline window : {D_full_frac:.4e} m2/s")
        print(f"{'':>12s}  full run, block window    : {D_full_same:.4e} m2/s")
        flag = "" if 0.9 <= slope <= 1.1 else "   <-- not clearly diffusive, check the window"
        print(f"{'':>12s}  log-log MSD slope in window: {slope:.2f}{flag}")

    if dD is not None:
        print(f"\nYeh-Hummer: T = {T_K:.2f} K, eta = {eta*1e3:.3f} mPa s, "
              f"L = {L_A:.2f} A, shift = +{dD:.3e} m2/s (constant; CI unchanged)")

    # ---- plots ----
    fig, axes = plt.subplots(2, 4, figsize=(17, 7))
    for j, (name, r) in enumerate(results.items()):
        ax = axes[0, j]
        for k, m in enumerate(r["msd_blocks"]):
            ax.plot(t_blk, m, lw=0.8, alpha=0.5, label="blocks" if k == 0 else None)
        ax.plot(t_blk, r["msd_mean"], "k", lw=1.8, label="block mean")
        ax.fill_between(t_blk, r["msd_mean"] - r["msd_half"], r["msd_mean"] + r["msd_half"],
                        color="k", alpha=0.15, label=f"{args.conf*100:.0f}% CI")
        keep = r["t_full"] <= t_blk[-1]
        ax.plot(r["t_full"][keep], r["msd_full"][keep], "r--", lw=1.2, label="full run")
        ax.axvspan(win_lo_ps, win_hi_ps, color="orange", alpha=0.12, label="fit window")
        ax.set_title(name); ax.set_xlabel("lag time / ps"); ax.set_ylabel("MSD / A^2")
        if j == 0:
            ax.legend(fontsize=7)

        ax = axes[1, j]
        scale = 1e-10
        x = np.arange(1, args.nblocks + 1)
        ax.plot(x, r["D_b"] / scale, "o", color="C0", label="block D")
        ax.axhline(r["mean"] / scale, color="k", label="mean")
        ax.axhspan((r["mean"] - r["half"]) / scale, (r["mean"] + r["half"]) / scale,
                   color="k", alpha=0.15, label=f"{args.conf*100:.0f}% CI")
        ax.axhline(r["D_full_frac"] / scale, color="r", ls="--", label="full run")
        refv = ref.get(ref_keys[name])
        if refv is not None:
            ax.axhline(refv / scale, color="g", ls=":", label="exp")
        ax.set_xticks(x); ax.set_xlabel("block"); ax.set_ylabel("D / 1e-10 m2/s")
        if j == 0:
            ax.legend(fontsize=7)
    fig.suptitle(f"{args.dump}: {args.nblocks} blocks x {nb*dt/1000:.2f} ns, "
                 f"fit window {win_lo_ps/1000:.2f}-{win_hi_ps/1000:.2f} ns", fontsize=10)
    fig.tight_layout()
    fig.savefig(args.out, dpi=140)
    print(f"\nPlot saved to {args.out}")


if __name__ == "__main__":
    main()