#!/usr/bin/env python3
"""
rcom_from_md.py -- estimate fragment-pair centre-of-mass distances (r_COM) from an
MD trajectory, for comparison with the published CL&Pol / OPLS&Pol values.

For every species pair it builds g(r) between MOLECULAR CENTRES OF MASS (not atoms),
in a single pass over the trajectory, then reports the first-peak position and the
onset of contact.

IMPORTANT: the published r_COM values are gas-phase dimer minima. A liquid COM-COM
g(r) peak is the most probable distance in the liquid and is usually longer, and here
it comes from the non-polar force field. Treat the result as an estimate / consistency
check, not as a QM reference.

Uses md_common.load_trajectory (same loading and equilibration cut as baseline.py).
Needs atom_style full (molecule IDs -> residues) and bonds in the LAMMPS data file, so
molecules can be unwrapped across periodic boundaries before taking each COM.

Usage:
    python rcom_from_md.py dump.lammpstrj --data data.lammps --salt pf6 \
        --cation-sel "type 9" --anion-sel "type 7" \
        --ec-sel "type 6" --dmc-sel "type 4" --stride 10 --start-step 7000000
"""
import argparse
import itertools
import numpy as np
from scipy.signal import savgol_filter, find_peaks
from MDAnalysis.lib.distances import distance_array

# Published r_COM (Angstrom) for comparison. Key = (species A, species B), either order.
#   Li-FSI: CL&Pol fragment.ff 2.548 (OPLS&Pol SI Table 10 gives 2.8245)
#   others: OPLS&Pol SI Table 10 (Li-PF6, Li-EC, Li-DMC, PF6-EC, PF6-DMC, EC-EC, EC-DMC, DMC-DMC)
PUBLISHED = {
    "pf6": {("Li", "PF6"): 3.2630, ("Li", "EC"): 3.6063, ("Li", "DMC"): 3.0620,
            ("PF6", "EC"): 4.5563, ("PF6", "DMC"): 4.4870,
            ("EC", "EC"): 4.3190, ("EC", "DMC"): 4.2130, ("DMC", "DMC"): 4.0370},
    "fsi": {("Li", "FSI"): 2.548, ("Li", "EC"): 3.6063, ("Li", "DMC"): 3.0620,
            ("EC", "EC"): 4.3190, ("EC", "DMC"): 4.2130, ("DMC", "DMC"): 4.0370},
    "otf": {("Li", "EC"): 3.6063, ("Li", "DMC"): 3.0620,
            ("EC", "EC"): 4.3190, ("EC", "DMC"): 4.2130, ("DMC", "DMC"): 4.0370},
}


def com_rdfs(u, species, pairs, rmax=12.0, nbins=240, start=0, stop=None, stride=1):
    """COM-COM g(r) for each pair, from one pass over the trajectory.

    species: dict name -> AtomGroup made of WHOLE molecules (use byres).
    pairs:   list of (name_a, name_b); a == b for like-species pairs.
    Returns r (bin centres), {pair: g(r)}, mean_volume, n_frames.
    """
    first_box = u.trajectory[start].dimensions[:3]
    rmax = min(rmax, 0.49 * float(np.min(first_box)))   # g(r) invalid beyond half the box
    edges = np.linspace(0.0, rmax, nbins + 1)
    hist = {p: np.zeros(nbins) for p in pairs}
    n_mol = {n: len(ag.residues) for n, ag in species.items()}
    vol, nfr = 0.0, 0
    for ts in u.trajectory[start:stop:stride]:
        coms = {n: ag.center_of_mass(compound="residues", unwrap=True) for n, ag in species.items()}
        for a, b in pairs:
            d = distance_array(coms[a], coms[b], box=ts.dimensions).ravel()
            if a == b:
                d = d[d > 1e-8]                          # drop self-distances
            hist[(a, b)] += np.histogram(d, bins=edges)[0]
        vol += ts.volume
        nfr += 1
    V = vol / nfr
    shell = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    g = {}
    for a, b in pairs:
        rho_b = (n_mol[b] - (1 if a == b else 0)) / V
        g[(a, b)] = hist[(a, b)] / nfr / (n_mol[a] * rho_b * shell)
    r = 0.5 * (edges[1:] + edges[:-1])
    return r, g, V, nfr


def first_peak(r, g, window=11, poly=3, rmin=1.5, prominence=0.2):
    """Position/height of the first g(r) maximum (height > 1) at r >= rmin, and the
    contact onset (first r >= rmin where the smoothed g(r) exceeds 0.5).
    rmin guards against single-count noise at tiny r, where the shell volume is ~0;
    molecular COMs cannot physically be that close. Falls back to the global maximum
    above rmin if no peak passes the height/prominence test."""
    gs = savgol_filter(g, window, poly) if len(g) > window else g
    ok = r >= rmin
    idx = np.where(ok)[0]
    pk, _ = find_peaks(gs[idx], height=1.0, prominence=prominence)
    # keep only peaks at least half as high as the tallest feature, so sparse-count
    # noise ahead of the real first peak cannot be mistaken for it
    pk = [p for p in pk if gs[idx][p] >= 0.5 * gs[idx].max()]
    i = int(idx[pk[0]]) if len(pk) else int(idx[np.argmax(gs[idx])])
    above = np.where(ok & (gs > 0.5))[0]
    onset = float(r[above[0]]) if len(above) else float("nan")
    return float(r[i]), float(gs[i]), onset, gs


def lookup(pub, a, b):
    return pub.get((a, b), pub.get((b, a)))


def main():
    from md_common import load_trajectory                # your module; kept out of module scope
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ap = argparse.ArgumentParser(description="r_COM estimates from COM-COM g(r)")
    ap.add_argument("dump")
    ap.add_argument("--data", required=True)
    ap.add_argument("--salt", required=True, choices=["otf", "fsi", "pf6"])
    ap.add_argument("--cation-sel", required=True)
    ap.add_argument("--anion-sel", required=True, help="one representative anion atom; expanded with byres")
    ap.add_argument("--ec-sel", required=True, help="one atom unique to each EC; expanded with byres")
    ap.add_argument("--dmc-sel", required=True, help="one atom unique to each DMC; expanded with byres")
    ap.add_argument("--dt-ps", type=float, default=1.0)
    ap.add_argument("--start-step", type=int, default=0)
    ap.add_argument("--dedupe", action="store_true")
    ap.add_argument("--stride", type=int, default=10, help="use every Nth frame")
    ap.add_argument("--rmax", type=float, default=12.0)
    ap.add_argument("--nbins", type=int, default=240)
    ap.add_argument("--rmin", type=float, default=1.5, help="ignore g(r) below this r when picking the first peak (A)")
    ap.add_argument("--all-pairs", action="store_true", help="also Li-Li and anion-anion")
    ap.add_argument("--out", default="rcom")
    args = ap.parse_args()

    u, cations, anions = load_trajectory(args.dump, args.data, args.cation_sel, args.anion_sel,
                                         dedupe=args.dedupe, start_step=args.start_step, dt_ps=args.dt_ps)
    A = args.salt.upper()
    species = {
        "Li": cations,
        A: u.select_atoms(f"byres ({args.anion_sel})"),
        "EC": u.select_atoms(f"byres ({args.ec_sel})"),
        "DMC": u.select_atoms(f"byres ({args.dmc_sel})"),
    }
    for n, ag in species.items():
        print(f"{n:>4s}: {len(ag.residues)} molecules, {len(ag)} atoms")
        if len(ag) == 0:
            raise SystemExit(f"selection for {n} matched nothing")

    pairs = [("Li", A), ("Li", "EC"), ("Li", "DMC"), (A, "EC"), (A, "DMC"),
             ("EC", "EC"), ("EC", "DMC"), ("DMC", "DMC")]
    if args.all_pairs:
        pairs += [("Li", "Li"), (A, A)]

    r, g, V, nfr = com_rdfs(u, species, pairs, rmax=args.rmax, nbins=args.nbins, stride=args.stride)
    print(f"\nUsed {nfr} frames (stride {args.stride}); mean volume {V:.0f} A^3; r up to {r[-1]:.2f} A")

    pub = PUBLISHED[args.salt]
    print(f"\n{'pair':<12s}{'peak r':>9s}{'g(peak)':>9s}{'onset r':>9s}{'published':>11s}{'peak-pub %':>12s}")
    fig, axes = plt.subplots(2, (len(pairs) + 1) // 2, figsize=(3.4 * ((len(pairs) + 1) // 2), 6), squeeze=False)
    for ax, (a, b) in zip(axes.ravel(), pairs):
        rp, hp, on, gs = first_peak(r, g[(a, b)], rmin=args.rmin)
        ref = lookup(pub, a, b)
        diff = f"{100 * (rp - ref) / ref:+.1f}" if ref else "-"
        print(f"{a + '-' + b:<12s}{rp:9.2f}{hp:9.2f}{on:9.2f}{(f'{ref:.3f}' if ref else '-'):>11s}{diff:>12s}")
        ax.plot(r, g[(a, b)], lw=0.6, color="0.7")
        ax.plot(r, gs, lw=1.2)
        ax.axvline(rp, ls="--", color="k", lw=0.8)
        if ref:
            ax.axvline(ref, ls=":", color="r", lw=0.8)
        ax.hlines(1.0, 0, r[-1], color="k", ls=":", lw=0.5)
        ax.set_title(f"{a}-{b}", fontsize=9)
        ax.set_xlabel("r_COM / A", fontsize=8)
    for ax in axes.ravel()[len(pairs):]:
        ax.axis("off")
    fig.suptitle("COM-COM g(r): dashed = MD peak, red dotted = published", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{args.out}_rdfs.png", dpi=140)

    with open(f"{args.out}_rdfs.csv", "w") as f:
        f.write("r," + ",".join(f"{a}-{b}" for a, b in pairs) + "\n")
        for i in range(len(r)):
            f.write(f"{r[i]:.4f}," + ",".join(f"{g[p][i]:.5f}" for p in pairs) + "\n")
    print(f"\nSaved {args.out}_rdfs.png and {args.out}_rdfs.csv")


if __name__ == "__main__":
    main()