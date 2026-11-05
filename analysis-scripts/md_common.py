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

Memory note: the equilibration cut (--start-step) and de-duplication (--dedupe)
are done ON DISK by streaming the dump and writing a trimmed sibling file, which
MDAnalysis then reads lazily frame by frame. Nothing here calls
transfer_to_memory, so RAM use does not scale with the number of frames
(except inside EinsteinMSD, which holds positions of the selected group only).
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


def _scan_frames(infile):
    """Stream the dump (one line at a time); return [[step, start_byte, end_byte], ...]
    in file order. Only byte offsets are kept in memory, never frame contents."""
    frames, pos, want_step = [], 0, False
    with open(infile, "rb") as f:
        for line in iter(f.readline, b""):
            if want_step:
                frames[-1][0] = int(line)
                want_step = False
            elif line.startswith(b"ITEM: TIMESTEP"):
                if frames:
                    frames[-1][2] = pos
                frames.append([None, pos, None])
                want_step = True
            pos += len(line)
    if frames:
        frames[-1][2] = pos
    return frames


def cut_dump(infile, outfile, start_step=0, dedupe=False):
    """Write only frames with step >= start_step to `outfile`. If dedupe, keep the
    LAST occurrence of each step (a restart continuation's version), in ascending
    step order. Low memory: frames are copied one at a time by byte range.
    Returns the number of frames written."""
    frames = [fr for fr in _scan_frames(infile) if fr[0] is not None and fr[0] >= start_step]
    if dedupe:
        last = {}
        for step, s, e in frames:
            last[step] = (s, e)
        spans = [last[k] for k in sorted(last)]
    else:
        spans = [(s, e) for _, s, e in frames]
    tmp = str(outfile) + ".tmp"
    with open(infile, "rb") as fin, open(tmp, "wb") as fout:
        for s, e in spans:
            fin.seek(s)
            fout.write(fin.read(e - s))
    os.replace(tmp, outfile)
    return len(spans)


def load_trajectory(dump, data, cation_sel, anion_sel, dedupe=False, start_step=0, dt_ps=1.0):
    """Open a LAMMPS dump as a disk-backed MDAnalysis Universe (frames are read
    lazily, not held in RAM), applying the equilibration cut at start_step and
    optional de-duplication via a cached trimmed file. Returns
    (universe, cations, anions); frame 0 is the first kept frame."""
    traj = dump
    if dedupe or start_step > 0:
        tag = f".s{start_step}" + (".dd" if dedupe else "")
        cut = str(Path(dump).with_suffix("")) + tag + ".lammpstrj"
        if not (os.path.exists(cut) and os.path.getmtime(cut) >= os.path.getmtime(dump)):
            print(f"Writing trimmed dump (step >= {start_step}, dedupe={dedupe}) -> {cut} ...")
            n = cut_dump(dump, cut, start_step, dedupe)
            print(f"  kept {n} frames")
            if n == 0:
                raise SystemExit(f"No frames with step >= {start_step} in {dump}.")
        traj = cut

    u = mda.Universe(data, traj, topology_format="DATA", format="LAMMPSDUMP", dt=dt_ps)

    cations = u.select_atoms(cation_sel)
    anions = u.select_atoms(anion_sel)
    if len(cations) == 0 or len(anions) == 0:
        raise SystemExit(
            f"Selection matched no atoms (cation: {len(cations)}, anion: {len(anions)}). "
            f"Check --cation-sel/--anion-sel -- if your data file uses numeric types "
            f"rather than type labels, try e.g. --cation-sel 'type 9'."
        )
    print(f"Using {len(u.trajectory)} frames from step "
          f"{u.trajectory[0].data.get('step', '?')} onward "
          f"({len(cations)} cations, {len(anions)} anions)")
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