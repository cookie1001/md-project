#!/usr/bin/env python3
"""
md_common.py -- shared trajectory-loading and MSD utilities used by
baseline.py, blockavg_msd.py, msd_endscan.py and msd_loglog.py, so every
script computes MSD and picks its fit window identically.

Fit window convention (all scripts):
    --start-lag       ABSOLUTE lag time in ns (default 2.0): must clear the
                      ballistic / caged regime, which is set by the physics
                      of the system, not by run length.
    --end-lag-frac    FRACTION of the MSD curve length (default 0.4): the
                      long-lag tail is noisy because few independent time
                      origins contribute, which scales with run length.
"""
import os
from pathlib import Path
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis.msd import EinsteinMSD

AMU_TO_G = 1.66053906660e-24


def add_window_args(ap):
    """Add the shared --start-lag / --end-lag-frac fit-window arguments."""
    ap.add_argument("--start-lag", type=float, default=2.0,
                    help="fit window start as an absolute lag time in ns (default 2.0)")
    ap.add_argument("--end-lag-frac", type=float, default=0.4,
                    help="fit window end as a fraction of the MSD curve length (default 0.4)")


def window_indices(t, start_lag_ns, end_lag_frac, min_points=5):
    """Index range [n0, n1) of the fit window on lag axis `t` (ps): n0 is the first
    lag >= start_lag_ns, n1 = int(end_lag_frac * len(t)). Errors out clearly if the
    window is empty or too short instead of failing inside polyfit."""
    if not 0.0 < end_lag_frac <= 1.0:
        raise SystemExit(f"--end-lag-frac must be in (0, 1], got {end_lag_frac}")
    if start_lag_ns < 0:
        raise SystemExit(f"--start-lag must be >= 0 ns, got {start_lag_ns}")
    n = len(t)
    n0 = int(np.searchsorted(t, start_lag_ns * 1e3 - 1e-6))
    n1 = int(end_lag_frac * n)
    if n1 - n0 < min_points:
        raise SystemExit(
            f"Fit window has only {max(n1 - n0, 0)} points: start lag {start_lag_ns:g} ns, "
            f"end {end_lag_frac:g} x {t[-1] / 1e3:.3f} ns = {end_lag_frac * t[-1] / 1e3:.3f} ns. "
            f"Lower --start-lag, raise --end-lag-frac, or use a longer run / fewer blocks."
        )
    return n0, n1


def dedupe_dump(infile, outfile):
    """Remove duplicate ITEM: TIMESTEP blocks, keeping the LAST occurrence of
    each (a restart continuation's version), written back in ascending order."""
    lines = open(infile).readlines()
    starts = [i for i, l in enumerate(lines) if l.startswith("ITEM: TIMESTEP")]
    starts.append(len(lines))
    seen = {}
    for k in range(len(starts) - 1):
        step = int(lines[starts[k] + 1].strip())
        seen[step] = (starts[k], starts[k + 1])
    with open(outfile, "w") as f:
        for step in sorted(seen):
            s, e = seen[step]
            f.writelines(lines[s:e])


def load_trajectory(dump, data, cation_sel, anion_sel, dedupe=False, start_step=0, dt_ps=1.0, stride=1):
    """Load a LAMMPS dump into an in-memory MDAnalysis Universe, apply the
    equilibration cut at start_step, and return (universe, cations, anions).
    Identical to the loading logic baseline.py used inline -- factored out
    here so both scripts select atoms and cut equilibration the same way."""
    traj = dump
    if dedupe:
        clean = str(Path(dump).with_suffix("")) + ".clean.lammpstrj"
        if not os.path.exists(clean):
            print(f"Deduplicating -> {clean} ...")
            dedupe_dump(dump, clean)
        traj = clean

    u = mda.Universe(data, traj, topology_format="DATA", format="LAMMPSDUMP", dt = dt_ps)

    cations = u.select_atoms(cation_sel)
    anions = u.select_atoms(anion_sel)
    if len(cations) == 0 or len(anions) == 0:
        raise SystemExit(
            f"Selection matched no atoms (cation: {len(cations)}, anion: {len(anions)}). "
            f"Check --cation-sel/--anion-sel -- if your data file uses numeric types "
            f"rather than type labels, try e.g. --cation-sel 'type 9'."
        )

    n = len(u.trajectory)
    step0 = u.trajectory[0].data["step"]
    dstep = u.trajectory[1].data["step"] - step0          # assumes constant dump interval
    start_frame = min(max(0, -(-(start_step - step0) // dstep)), n - 1)
    print(f"Using {len(range(start_frame, n, stride))}/{n} frames (stride {stride}) "
          f"from step {step0 + start_frame * dstep} onward "
          f"({len(cations)} cations, {len(anions)} anions)")
    u.transfer_to_memory(start=start_frame, step=stride, verbose=True)
    return u, cations, anions


def compute_msd(atomgroup, dt_ps):
    """Ensemble- and time-origin-averaged MSD. fft=True already averages over
    every possible time origin (the FCA/order-N algorithm) -- NOT a single
    t=0 reference -- so this is already the "multiple time origins" method.
    Also returns the per-particle MSD array so callers can look at spread
    across individual ions, not just the mean curve.

    Returns: t (ps), msd_mean (A^2, ensemble avg over atomgroup),
             msd_by_particle (n_frames x n_atoms, A^2)
    """
    calc = EinsteinMSD(atomgroup, select="all", msd_type="xyz", fft=True)
    calc.run()
    msd_mean = calc.results.timeseries
    msd_by_particle = calc.results.msds_by_particle  # (n_frames, n_atoms)
    t = np.arange(len(msd_mean)) * dt_ps
    return t, msd_mean, msd_by_particle


def fit_D(t, msd, start_lag_ns, end_lag_frac):
    """D via MSD(t) = 6*D*t, fit from an ABSOLUTE start lag (ns) to a FRACTION of
    the curve length -- the start skips the ballistic/caged region, the end skips
    the noisy long-lag tail (fewer independent time-origin windows contribute out
    there). Works on any 1D MSD curve -- the ensemble mean or a single particle's.
    Pass (0.0, 1.0) to fit a whole pre-sliced curve."""
    n0, n1 = window_indices(t, start_lag_ns, end_lag_frac)
    slope, _ = np.polyfit(t[n0:n1], msd[n0:n1], 1)  # A^2/ps
    D = slope * 1e-20 / 1e-12 / 6.0  # A^2/ps -> m^2/s, /(2*ndim) with ndim=3
    return D


def density_gcm3(universe):
    total_mass_amu = universe.atoms.masses.sum()  # fixed, same every frame
    densities = [total_mass_amu * AMU_TO_G / (np.prod(ts.dimensions[:3]) * 1e-24)
                 for ts in universe.trajectory]
    return float(np.mean(densities))


def report(name, val, target, unit=""):
    if target is None:
        print(f"{name:>12s}: {val:.4e}{unit}")
    else:
        err = 100 * (val - target) / target
        print(f"{name:>12s}: {val:.4e}{unit}  (exp {target:.4e}{unit}, {err:+.2f}%)")