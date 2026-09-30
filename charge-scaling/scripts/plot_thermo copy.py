#!/usr/bin/env python3
"""
plot_thermo.py -- summarise a LAMMPS thermo log for an OTF/FSI/PF6 run.

Usage:
    python plot_thermo.py log.lammps --salt otf
    python plot_thermo.py log.lammps --salt fsi --block -1

Reads the chosen thermo block (default: the last one, i.e. production),
prints mean +/- std for every logged column, and compares Temp/Press/
Density against reference_data.json. Saves one PNG per column to
./thermo_plots/.
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def parse_log(path):
    """Return a list of (header, ndarray) thermo blocks found in the log."""
    blocks, header, rows = [], None, []
    with open(path) as f:
        for line in f:
            toks = line.split()
            if not toks:
                continue
            if toks[0] == "Step" and not toks[1][0].isdigit():
                if header and rows:
                    blocks.append((header, np.array(rows, dtype=float)))
                header, rows = toks, []
                continue
            if header:
                if line.startswith("Loop time"):
                    if rows:
                        blocks.append((header, np.array(rows, dtype=float)))
                    header, rows = None, []
                    continue
                try:
                    rows.append([float(x) for x in toks])
                except ValueError:
                    continue  # non-numeric line inside a thermo block
    if header and rows:
        blocks.append((header, np.array(rows, dtype=float)))
    return blocks


def main():
    ap = argparse.ArgumentParser(description="Summarise LAMMPS thermo output.")
    ap.add_argument("log", help="LAMMPS log file")
    ap.add_argument("--salt", choices=["otf", "fsi", "pf6"], default="otf")
    ap.add_argument("--block", type=int, default=-1,
                     help="which thermo block to analyse (default: last = production run)")
    ap.add_argument("--ref", default=str(Path(__file__).with_name("reference_data.json")))
    ap.add_argument("--outdir", default="thermo_plots")
    args = ap.parse_args()

    blocks = parse_log(args.log)
    if not blocks:
        sys.exit(f"No thermo blocks found in {args.log}")
    header, data = blocks[args.block]

    ref = json.load(open(args.ref))[args.salt]

    outdir = Path(args.outdir)
    outdir.mkdir(exist_ok=True)
    step = data[:, header.index("Step")]

    print(f"\n=== {args.log} | block {args.block} ({len(data)} rows) | salt={args.salt.upper()} ===")
    for i, name in enumerate(header):
        col = data[:, i]
        mean, std = col.mean(), col.std()
        line = f"{name:>10s}: {mean:12.4f} +/- {std:9.4f}"

        if name == "Temp" and ref.get("target_T_K"):
            err = 100 * (mean - ref["target_T_K"]) / ref["target_T_K"]
            line += f"   (target {ref['target_T_K']:.2f} K, {err:+.2f}%)"
        elif name == "Press" and ref.get("target_P_atm") is not None:
            line += f"   (target {ref['target_P_atm']:.3f} atm, delta={mean - ref['target_P_atm']:+.3f})"
        elif name.lower().startswith("dens") and ref.get("density_gcm3"):
            err = 100 * (mean - ref["density_gcm3"]) / ref["density_gcm3"]
            line += f"   (exp {ref['density_gcm3']:.4f} g/cm3, {err:+.2f}%)"
        print(line)

        plt.figure(figsize=(5, 3))
        plt.plot(step, col, lw=0.8)
        plt.xlabel("Step"); plt.ylabel(name); plt.tight_layout()
        plt.savefig(outdir / f"{name}.png", dpi=140)
        plt.close()
    print(f"\nPlots saved to {outdir}/")


if __name__ == "__main__":
    main()
