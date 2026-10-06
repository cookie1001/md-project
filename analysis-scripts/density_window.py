#!/usr/bin/env python3
"""
density_window.py -- how much does the equilibrium density (and the box
rescale factor) depend on the length of the averaging window?

Reads the thermo output of an NPT equilibration LAMMPS log and, for each
trailing window (default 1, 2, 3, 4, 5 ns), reports:
  - mean density +/- block-averaged standard error
  - mean volume
  - lscale = (V_avg / V_last)^(1/3), i.e. the factor your equilibration
    script applies with `change_box ... scale ${lscale}` when it rescales the
    final snapshot to the time-averaged volume (V_last = last thermo value,
    the instantaneous volume at write_data)
and plots rolling (trailing) means so you can see whether the last 1 ns had
already converged.

Needs thermo_style columns Step, Vol/Volume and Density (as in your
production thermo_style).

Usage:
    python density_window.py log.eq.lammps --dt-fs 2.0 \
        --windows-ns 1 2 3 4 5 --salt otf
"""
import argparse, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from md_common import report


def parse_thermo(logfile):
    """Return a list of (header, ndarray) -- one per thermo block ('Step ...'
    header to 'Loop time'). A run that was killed mid-block (no 'Loop time')
    is still returned."""
    blocks, header, rows = [], None, []
    with open(logfile) as f:
        for line in f:
            s = line.split()
            if not s:
                continue
            if header is None:
                if s[0] == "Step":
                    header, rows = s, []
                continue
            if s[0] == "Loop":
                if rows:
                    blocks.append((header, np.array(rows)))
                header = None
                continue
            try:
                vals = [float(x) for x in s]
            except ValueError:
                continue  # WARNING / SHAKE stats lines etc.
            if len(vals) == len(header):
                rows.append(vals)
    if header is not None and rows:
        blocks.append((header, np.array(rows)))
    return blocks


def find_col(header, *names):
    low = [h.lower() for h in header]
    for n in names:
        if n.lower() in low:
            return low.index(n.lower())
    return None


def block_sem(x, nblocks):
    """Standard error of the mean from nblocks equal blocks of x."""
    if len(x) < nblocks * 2:
        return float("nan")
    means = np.array([b.mean() for b in np.array_split(x, nblocks)])
    return means.std(ddof=1) / np.sqrt(nblocks)


def trailing_mean(x, n):
    """Mean of the n most recent points at each index (nan until n points exist)."""
    c = np.cumsum(np.insert(x, 0, 0.0))
    out = np.full(len(x), np.nan)
    out[n - 1:] = (c[n:] - c[:-n]) / n
    return out


def main():
    ap = argparse.ArgumentParser(description="Density / rescale factor vs averaging-window length from an NPT equilibration log.")
    ap.add_argument("log", help="LAMMPS log file containing the NPT equilibration thermo output")
    ap.add_argument("--dt-fs", type=float, default=2.0, help="MD timestep in fs (converts Step to time)")
    ap.add_argument("--run-index", type=int, default=-1, help="which thermo block in the log to use (default: last; use --list-blocks to see them)")
    ap.add_argument("--list-blocks", action="store_true", help="print the thermo blocks found and exit")
    ap.add_argument("--windows-ns", type=float, nargs="+", default=[1, 2, 3, 4, 5], help="trailing window lengths in ns")
    ap.add_argument("--nblocks", type=int, default=5, help="blocks for the block-averaged standard error")
    ap.add_argument("--salt", choices=["otf", "fsi", "pf6"], default=None, help="optional: compare against reference density")
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--out", default="density_window.png")
    args = ap.parse_args()

    blocks = parse_thermo(args.log)
    if not blocks:
        raise SystemExit("No thermo blocks found in the log.")
    if args.list_blocks:
        for i, (h, d) in enumerate(blocks):
            print(f"block {i}: {len(d)} rows, steps {int(d[0, 0])} -> {int(d[-1, 0])}, columns: {' '.join(h)}")
        return

    header, data = blocks[args.run_index]
    c_step = find_col(header, "Step")
    c_vol = find_col(header, "Vol", "Volume")
    c_rho = find_col(header, "Density")
    if None in (c_step, c_vol, c_rho):
        raise SystemExit(f"Need Step, Vol/Volume and Density columns; found: {' '.join(header)}")

    step, vol, rho = data[:, c_step], data[:, c_vol], data[:, c_rho]
    t_ns = (step - step[0]) * args.dt_fs * 1e-6
    dt_sample = float(np.median(np.diff(t_ns)))
    total_ns = t_ns[-1]
    print(f"{args.log}: block {args.run_index}, {len(step)} thermo rows, {total_ns:.3f} ns, "
          f"sampled every {dt_sample * 1e3:.2f} ps")
    print(f"last-frame (snapshot) volume = {vol[-1]:.3f} A^3, density = {rho[-1]:.5f} g/cm3\n")

    ref = None
    if args.salt:
        ref = json.load(open(args.ref))[args.salt].get("density_gcm3")

    print(f"{'window/ns':>9s} {'n':>6s} {'<density>':>11s} {'+/- SEM':>9s} {'<volume>':>12s} {'lscale':>17s} {'vs longest':>11s}")
    results = []
    for W in args.windows_ns:
        if W > total_ns:
            print(f"{W:9.2f}   (longer than the {total_ns:.2f} ns block -- skipped)")
            continue
        mask = t_ns >= t_ns[-1] - W
        r, v = rho[mask], vol[mask]
        lscale = (v.mean() / vol[-1]) ** (1.0 / 3.0)
        results.append((W, int(mask.sum()), r.mean(), block_sem(r, args.nblocks), v.mean(), lscale))

    if not results:
        raise SystemExit("No window fits inside the run.")
    longest = results[-1][2]
    for W, n, rm, rs, vm, ls in results:
        print(f"{W:9.2f} {n:6d} {rm:11.5f} {rs:9.5f} {vm:12.3f} {ls:17.15f} {100 * (rm - longest) / longest:+10.3f}%")
    print(f"('vs longest' = deviation from the longest window, {results[-1][0]:g} ns)")
    if ref is not None:
        print()
        for W, _, rm, _, _, _ in results:
            report(f"rho {W:g} ns", rm, ref, " g/cm3")

    # --- plots ---
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6, 6.5), gridspec_kw={"height_ratios": [2, 1.3]})
    ax1.plot(t_ns, rho, color="0.8", lw=0.6, label="instantaneous")
    for W, *_ in results:
        npts = max(1, int(round(W / dt_sample)))
        ax1.plot(t_ns, trailing_mean(rho, npts), lw=1.2, label=f"trailing {W:g} ns mean")
    if ref is not None:
        ax1.axhline(ref, color="k", ls="--", lw=0.8, label="reference")
    ax1.set_xlabel("equilibration time / ns"); ax1.set_ylabel("density / g cm$^{-3}$")
    ax1.legend(fontsize=7); ax1.set_title("Trailing mean density (value at time t = mean of the preceding W ns)", fontsize=8)

    Ws = [r[0] for r in results]
    ax2.errorbar(Ws, [r[2] for r in results], yerr=[r[3] for r in results], fmt="o-", capsize=3)
    ax2.set_xlabel("averaging window (ending at last frame) / ns"); ax2.set_ylabel("<density> / g cm$^{-3}$")
    if ref is not None:
        ax2.axhline(ref, color="k", ls="--", lw=0.8)
    fig.tight_layout()
    fig.savefig(args.out, dpi=140)
    print(f"\nPlot saved to {args.out}")


if __name__ == "__main__":
    main()
