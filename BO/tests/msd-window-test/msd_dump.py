#!/usr/bin/env python3
"""MSD curves (Li, P, EC, DMC; raw, no YH) from one LAMMPS dump -> npz. Frames from --start-step to --stop-step."""
import argparse, numpy as np, MDAnalysis as mda
from MDAnalysis.analysis.msd import EinsteinMSD
ap = argparse.ArgumentParser(); ap.add_argument("dump"); ap.add_argument("data"); ap.add_argument("out")
ap.add_argument("--start-step", type=int, default=500000); ap.add_argument("--stop-step", type=int); ap.add_argument("--timestep-fs", type=float, default=2.0)
a = ap.parse_args()
u = mda.Universe(a.data, a.dump, topology_format="DATA", format="LAMMPSDUMP")
s0 = u.trajectory[0].data["step"]; ds = u.trajectory[1].data["step"] - s0
f0 = -(-(a.start_step - s0) // ds); f1 = len(u.trajectory) if a.stop_step is None else min(len(u.trajectory), (a.stop_step - s0) // ds + 1)
dt = ds * a.timestep_fs / 1000; res = {}
for k, sel in (("Li", "type 10"), ("PF6", "type 8"), ("EC", "type 7"), ("DMC", "type 4")):
    m = EinsteinMSD(u, select=sel, msd_type="xyz", fft=True); m.run(start=f0, stop=f1); res[k] = m.results.timeseries
res["t_ps"] = np.arange(len(res["Li"])) * dt
L = np.mean([u.trajectory[i].dimensions[0] for i in (f0, f1 - 1)]); res["L_A"] = L
np.savez(a.out, **res); print(a.out, len(res["Li"]), "frames", f"{res['t_ps'][-1]/1000:.1f} ns")
