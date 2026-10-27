#!/usr/bin/env python3
"""
cn_blocks.py -- block-averaged Li+ coordination numbers, to judge how much of the
start of production to discard.

Counts, in every frame, how many EC / DMC / anion MOLECULES have at least one
coordinating atom within a cutoff of each Li+ (the same definition as
solvation_analysis: one carbonyl O for EC/DMC, the --anion-coord-sel atoms for the
anion), averages over Li, then over blocks of consecutive frames.

Cutoffs: by default the first trough of the trajectory-averaged Li-X g(r) (computed
here in a first pass, using the same loaded frames). Override with --cutoff-ec etc.
Fix them if you want block values that are comparable between runs.

Outputs (<out>):
    <out>.csv   per-block CN for each species and the total
    <out>.png   block CN vs time, and the mean of the remaining blocks vs the number
                of leading blocks discarded (+/- SEM of those blocks)
and a printed table plus a heuristic suggested skip.

Run it with --start-step 0 (or an early step) to see the whole run; the number it
suggests is then the --start-step to use elsewhere. --start-step drops frames from
EVERYTHING (MSD, density, CN, RDFs); the --fit-start-frac / --fit-end-frac options
act only on the MSD curve that is left after that cut.

Usage:
    python cn_blocks.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type 1" --anion-sel "type 7" --anion-coord-sel "type 8" \
        --ec-sel "type 6" --dmc-sel "type 4" --o-sel "type 2" --dt-ps 2.0 --nblocks 20
"""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter, find_peaks
from MDAnalysis.lib.distances import distance_array

from md_common import load_trajectory


def first_trough(r, g, rmin=1.5, default=3.0):
    """First minimum after the first peak of g(r) (smoothed). Returns (cutoff, found)."""
    gs = savgol_filter(g, 9, 3) if len(g) > 9 else g
    idx = np.where(r >= rmin)[0]
    pk, _ = find_peaks(gs[idx], height=1.0, prominence=0.2)
    if len(pk) == 0:
        return default, False
    p = idx[pk[0]]
    tr, _ = find_peaks(-gs[p:], prominence=0.05)
    if len(tr) == 0:
        return default, False
    return float(r[p + tr[0]]), True


def mol_onehot(group):
    """(n_atoms x n_molecules) 0/1 matrix mapping coordinating atoms to molecules."""
    _, inv = np.unique(group.resindices, return_inverse=True)
    m = np.zeros((len(group), inv.max() + 1))
    m[np.arange(len(group)), inv] = 1.0
    return m


def main():
    ap = argparse.ArgumentParser(description="Block-averaged Li+ coordination numbers vs time.")
    ap.add_argument("dump")
    ap.add_argument("--data", required=True)
    ap.add_argument("--salt", required=True, choices=["otf", "fsi", "pf6"])
    ap.add_argument("--cation-sel", required=True)
    ap.add_argument("--anion-sel", required=True, help="one representative anion atom (expanded with byres)")
    ap.add_argument("--anion-coord-sel", required=True, help='anion coordinating atom type, e.g. "type 8"')
    ap.add_argument("--ec-sel", required=True)
    ap.add_argument("--dmc-sel", required=True)
    ap.add_argument("--o-sel", required=True, help="shared carbonyl-O type for EC and DMC")
    ap.add_argument("--dt-ps", type=float, default=1.0)
    ap.add_argument("--start-step", type=int, default=0)
    ap.add_argument("--dedupe", action="store_true")
    ap.add_argument("--nblocks", type=int, default=20, help="number of equal blocks")
    ap.add_argument("--stride", type=int, default=1, help="use every Nth frame")
    ap.add_argument("--cutoff-ec", type=float, default=None)
    ap.add_argument("--cutoff-dmc", type=float, default=None)
    ap.add_argument("--cutoff-anion", type=float, default=None)
    ap.add_argument("--out", default="cn_blocks")
    args = ap.parse_args()

    u, cations, anions = load_trajectory(args.dump, args.data, args.cation_sel, args.anion_sel,
                                         dedupe=args.dedupe, start_step=args.start_step, dt_ps=args.dt_ps)
    A = args.salt.upper()
    groups = {
        "EC": u.select_atoms(f"(byres ({args.ec_sel})) and ({args.o_sel})"),
        "DMC": u.select_atoms(f"(byres ({args.dmc_sel})) and ({args.o_sel})"),
        A: u.select_atoms(f"(byres ({args.anion_sel})) and ({args.anion_coord_sel})"),
    }
    for n, g in groups.items():
        if len(g) == 0:
            raise SystemExit(f"coordinating group for {n} matched no atoms; check the selections")
    names = list(groups)
    onehot = {n: mol_onehot(g) for n, g in groups.items()}
    frames = list(range(0, len(u.trajectory), args.stride))
    nf = len(frames)
    if nf < args.nblocks:
        raise SystemExit(f"only {nf} frames for {args.nblocks} blocks; lower --nblocks or --stride")

    # pass 1: trajectory-averaged Li-X g(r) -> cutoffs (skipped if all three are given)
    user_cut = {"EC": args.cutoff_ec, "DMC": args.cutoff_dmc, A: args.cutoff_anion}
    cut = {}
    if all(v is not None for v in user_cut.values()):
        cut = dict(user_cut)
    else:
        edges = np.linspace(0, 10, 101)
        hist = {n: np.zeros(100) for n in names}
        vol = 0.0
        for f in frames:
            ts = u.trajectory[f]
            vol += ts.volume
            for n in names:
                d = distance_array(cations.positions, groups[n].positions, box=ts.dimensions).ravel()
                hist[n] += np.histogram(d, bins=edges)[0]
        r = 0.5 * (edges[1:] + edges[:-1])
        shell = 4 / 3 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
        V = vol / nf
        for n in names:
            g = hist[n] / nf / (len(cations) * len(groups[n]) / V * shell)
            c, ok = first_trough(r, g)
            cut[n] = user_cut[n] if user_cut[n] is not None else c
            if user_cut[n] is None and not ok:
                print(f"WARNING: no clear g(r) trough for {n}; using {c:.2f} A. Pass --cutoff-{n.lower() if n != A else 'anion'}.")
    print("Cutoffs (A): " + ", ".join(f"{n} {cut[n]:.2f}" for n in names))

    # pass 2: per-frame CN (molecules with >=1 coordinating atom inside the cutoff, mean over Li)
    cn = np.zeros((nf, len(names)))
    for k, f in enumerate(frames):
        ts = u.trajectory[f]
        for j, n in enumerate(names):
            within = (distance_array(cations.positions, groups[n].positions, box=ts.dimensions) <= cut[n]).astype(float)
            cn[k, j] = ((within @ onehot[n]) > 0).sum(axis=1).mean()
    tot = cn.sum(axis=1, keepdims=True)
    cn = np.hstack([cn, tot])
    cols = names + ["total"]

    # blocks
    edges_b = np.linspace(0, nf, args.nblocks + 1).astype(int)
    blocks = np.array([cn[edges_b[i]:edges_b[i + 1]].mean(axis=0) for i in range(args.nblocks)])
    t_ns = np.array([(0.5 * (edges_b[i] + edges_b[i + 1]) * args.stride) * args.dt_ps * 1e-3 for i in range(args.nblocks)])
    block_len_ns = nf / args.nblocks * args.stride * args.dt_ps * 1e-3

    # running mean of the blocks that remain after discarding the first k
    ks = np.arange(0, args.nblocks - 2)
    rem_mean = np.array([blocks[k:].mean(axis=0) for k in ks])
    rem_sem = np.array([blocks[k:].std(axis=0, ddof=1) / np.sqrt(args.nblocks - k) for k in ks])

    # heuristic: smallest k whose remaining mean agrees with the mean of the last half
    # to within 2 SEM of that last half, for every column
    half = blocks[args.nblocks // 2:]
    ref_m = half.mean(axis=0)
    ref_s = half.std(axis=0, ddof=1) / np.sqrt(len(half))
    sug = None
    for k in ks:
        if np.all(np.abs(rem_mean[k] - ref_m) <= 2 * np.maximum(ref_s, 1e-12)):
            sug = int(k)
            break

    print(f"\n{nf} frames used, {args.nblocks} blocks of {block_len_ns:.3f} ns "
          f"(time measured from the first retained frame)")
    print(f"{'block':>5s} {'t_mid/ns':>9s} " + " ".join(f"{c:>8s}" for c in cols))
    for i in range(args.nblocks):
        print(f"{i:5d} {t_ns[i]:9.3f} " + " ".join(f"{blocks[i, j]:8.3f}" for j in range(len(cols))))
    print(f"\nMean of the remaining blocks if the first k are discarded (+/- SEM over those blocks):")
    print(f"{'k':>3s} {'skip/ns':>8s} " + " ".join(f"{c:>16s}" for c in cols))
    for k in ks:
        print(f"{k:3d} {k * block_len_ns:8.3f} " + " ".join(f"{rem_mean[k, j]:8.3f}+/-{rem_sem[k, j]:5.3f}" for j in range(len(cols))))
    if sug is None:
        print("\nHeuristic: no skip made the remaining mean agree with the last half within 2 SEM -- "
              "CN is still drifting or the run is too short.")
    else:
        print(f"\nHeuristic suggestion: skip the first {sug} block(s) = {sug * block_len_ns:.2f} ns "
              f"(smallest k whose remaining mean matches the last-half mean within 2 SEM for every column).")
        print("  It is a guide, not a test: look at the plot, and note the SEM treats blocks as independent.")

    with open(f"{args.out}.csv", "w") as fh:
        fh.write("block,t_mid_ns," + ",".join(cols) + "\n")
        for i in range(args.nblocks):
            fh.write(f"{i},{t_ns[i]:.4f}," + ",".join(f"{blocks[i, j]:.5f}" for j in range(len(cols))) + "\n")

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for j, c in enumerate(cols):
        a1.plot(t_ns, blocks[:, j], "o-", ms=3, label=c)
        a2.errorbar(ks * block_len_ns, rem_mean[:, j], yerr=rem_sem[:, j], fmt="o-", ms=3, capsize=2, label=c)
    a1.set_xlabel("block mid-time / ns"); a1.set_ylabel("Li+ coordination number"); a1.set_title(f"block CN ({block_len_ns:.2f} ns blocks)")
    a2.set_xlabel("time discarded from start / ns"); a2.set_ylabel("mean CN of remaining blocks"); a2.set_title("effect of discarding the start")
    if sug is not None:
        a2.axvline(sug * block_len_ns, color="k", ls="--", lw=0.8, label="suggested skip")
    a1.legend(fontsize=7); a2.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{args.out}.png", dpi=140)
    print(f"\nSaved {args.out}.csv and {args.out}.png")


if __name__ == "__main__":
    main()