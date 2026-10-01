#!/usr/bin/env python3
"""
thermo_blockavg.py -- block-average any/all columns of a LAMMPS thermo log
(density, volume, temp, pressure, energies, ...) to check whether a run
phase (e.g. your 7 ns NPT equilibration) has actually plateaued, rather
than trusting the last-1-ns average alone. Reuses the report() formatter
from md_common.py for consistent output with baseline.py/msd_loglog.py.

A LAMMPS log can contain several thermo tables -- one per `minimize` or
`run` command (e.g. minimize, NPT equilibration, NVT production). Run once
without --run-index to list what's in the file (with exact column names
and row counts), then pick the block you want.

Usage:
    python thermo_blockavg.py log.lammps                  # lists blocks
    python thermo_blockavg.py log.lammps --run-index 1 \
        --columns Density Volume Temp Press --n-blocks 20 --dt-fs 2.0
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Not imported from md_common: report() has no trajectory dependency, so
# duplicating this one small function here avoids pulling in MDAnalysis
# (md_common's import) just to analyze a thermo log.
def report(name, val, target, unit=""):
    if target is None:
        print(f"{name:>20s}: {val:.4e}{unit}")
    else:
        err = 100 * (val - target) / target
        print(f"{name:>20s}: {val:.4e}{unit}  (exp {target:.4e}{unit}, {err:+.2f}%)")


def _is_float(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def parse_log_thermo_blocks(path):
    """Extract every thermo table in a LAMMPS log as (header, data) pairs.
    A table is any whitespace-separated block whose first line is NOT
    all-numeric (the header), followed by >=2 rows that ARE all-numeric
    and match the header's column count. Banners, 'Loop time of ...'
    lines, and WARNINGs are skipped automatically -- they never produce
    enough matching rows to form a block, so no special-casing is needed."""
    with open(path) as f:
        lines = f.readlines()
    blocks = []
    header, rows = None, []
    i, n = 0, len(lines)
    while i < n:
        tokens = lines[i].split()
        if header is None:
            if len(tokens) >= 2 and not all(_is_float(t) for t in tokens):
                header, rows = tokens, []
            i += 1
            continue
        if tokens and len(tokens) == len(header) and all(_is_float(t) for t in tokens):
            rows.append([float(t) for t in tokens])
            i += 1
        else:
            if len(rows) >= 2:
                blocks.append((header, np.array(rows)))
            header, rows = None, []
            # don't advance i -- let this line be re-tested as a header
    if header is not None and len(rows) >= 2:
        blocks.append((header, np.array(rows)))
    return blocks


def list_blocks(blocks):
    print(f"Found {len(blocks)} thermo block(s) in this log:\n")
    for idx, (header, data) in enumerate(blocks):
        step_col = header.index("Step") if "Step" in header else 0
        print(f"  [{idx}] {len(data):6d} rows, steps {data[0, step_col]:.0f} -> "
              f"{data[-1, step_col]:.0f}, columns: {', '.join(header)}")
    print("\nPick one with --run-index N (e.g. your NPT equilibration block), "
          "and use the exact column names printed above with --columns.")


def block_average(x, y, n_blocks):
    """Split (x, y) into n_blocks equal-size chunks (by row count) and
    return block-midpoint x, block mean y, block std y."""
    n = len(y)
    edges = np.linspace(0, n, n_blocks + 1).astype(int)
    x_mid, y_mean, y_std = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        if b <= a:
            continue
        x_mid.append(x[a:b].mean())
        y_mean.append(y[a:b].mean())
        y_std.append(y[a:b].std(ddof=1) if b - a > 1 else 0.0)
    return np.array(x_mid), np.array(y_mean), np.array(y_std)


def trend_check(x_mid, y_mean):
    """Linear fit of block means vs time/step, plus a simple first-quarter
    vs last-quarter comparison -- a nonzero trend relative to the overall
    spread suggests the quantity hasn't plateaued over this window yet."""
    if len(x_mid) >= 3:
        (slope, intercept), cov = np.polyfit(x_mid, y_mean, 1, cov=True)
        slope_err = np.sqrt(cov[0, 0])
    else:
        slope, intercept = np.polyfit(x_mid, y_mean, 1)
        slope_err = float("nan")  # need >=3 blocks for a covariance estimate
    overall_mean = y_mean.mean()
    total_drift = slope * (x_mid[-1] - x_mid[0])
    q = max(1, len(y_mean) // 4)
    first_q, last_q = y_mean[:q].mean(), y_mean[-q:].mean()
    return {
        "slope": slope, "slope_err": slope_err,
        "total_drift_pct": 100 * total_drift / overall_mean if overall_mean else float("nan"),
        "first_quarter_mean": first_q, "last_quarter_mean": last_q,
        "first_vs_last_pct": 100 * (last_q - first_q) / overall_mean if overall_mean else float("nan"),
    }


def main():
    ap = argparse.ArgumentParser(description="Block-average LAMMPS thermo log columns to check equilibration/plateau.")
    ap.add_argument("log", help="LAMMPS log file")
    ap.add_argument("--run-index", type=int, default=None, help="which thermo block to analyze (see listing if omitted)")
    ap.add_argument("--columns", nargs="+", default=None,
                     help="thermo column names to analyze, exactly as printed by the listing "
                          "(default: all columns except Step/CPU)")
    ap.add_argument("--n-blocks", type=int, default=20, help="number of equal-size blocks to average over")
    ap.add_argument("--dt-fs", type=float, default=None, help="timestep in fs, to show x-axis in ns instead of steps")
    ap.add_argument("--out", default="thermo_blockavg.png")
    args = ap.parse_args()

    blocks = parse_log_thermo_blocks(args.log)
    if not blocks:
        raise SystemExit(f"No thermo tables found in {args.log}. Check the file is a LAMMPS log, "
                          f"not a dump/data file.")

    if args.run_index is None:
        list_blocks(blocks)
        return

    if not (0 <= args.run_index < len(blocks)):
        raise SystemExit(f"--run-index {args.run_index} out of range (found {len(blocks)} blocks, "
                          f"indices 0..{len(blocks) - 1}).")

    header, data = blocks[args.run_index]
    step_col = header.index("Step") if "Step" in header else 0
    steps = data[:, step_col]
    x = steps * args.dt_fs / 1e6 if args.dt_fs else steps  # ns if dt given, else raw steps
    x_label = "time / ns" if args.dt_fs else "step"

    skip = {"Step", "CPU"}
    cols = args.columns if args.columns else [h for h in header if h not in skip]
    missing = [c for c in cols if c not in header]
    if missing:
        raise SystemExit(f"Column(s) not found in block {args.run_index}: {missing}. "
                          f"Available: {', '.join(header)}")

    n = len(cols)
    ncols = 2
    nrows = (n + 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(10, 3.2 * nrows), squeeze=False)

    print(f"\n=== {args.log} | block [{args.run_index}] | {len(data)} rows "
          f"| {args.n_blocks} sub-blocks ===")
    for i, col in enumerate(cols):
        y = data[:, header.index(col)]
        x_mid, y_mean, y_std = block_average(x, y, args.n_blocks)
        t = trend_check(x_mid, y_mean)

        ax = axes[i // ncols][i % ncols]
        ax.plot(x, y, color="lightgray", lw=0.6, label="raw")
        ax.errorbar(x_mid, y_mean, yerr=y_std, fmt="o-", ms=4, capsize=2, label="block mean")
        ax.set_xlabel(x_label); ax.set_ylabel(col); ax.set_title(col)
        ax.legend(fontsize=7)

        print(f"\n--- {col} ---")
        report("overall mean", y.mean(), None)
        report("overall std", y.std(ddof=1), None)
        report("1st quarter mean", t["first_quarter_mean"], None)
        report("last quarter mean", t["last_quarter_mean"], None)
        print(f"  first->last quarter change: {t['first_vs_last_pct']:+.3f}% of overall mean")
        print(f"  linear trend over full window: {t['total_drift_pct']:+.3f}% of overall mean "
              f"(slope {t['slope']:.4e} +/- {t['slope_err']:.4e} per unit x)")
        if abs(t["first_vs_last_pct"]) > 1.0:
            print(f"  -> {col} may not have plateaued over this window -- consider extending this phase")

    for j in range(n, nrows * ncols):
        axes[j // ncols][j % ncols].axis("off")

    plt.tight_layout()
    plt.savefig(args.out, dpi=140)
    print(f"\nPlot saved to {args.out}")


if __name__ == "__main__":
    main()
