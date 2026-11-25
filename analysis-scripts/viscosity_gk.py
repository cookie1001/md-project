#!/usr/bin/env python3
"""
viscosity_gk.py -- Green-Kubo shear viscosity from the file written by this LAMMPS line in the production input:

    variable pxy equal pxy
    variable pxz equal pxz
    variable pyz equal pyz
    fix GK all ave/correlate 5 5000 25000 v_pxy v_pxz v_pyz type auto file gk_acf.dat ave running

(samples the off-diagonal pressure every 5 steps = 10 fs, correlation out to 5000 x 10 fs = 50 ps, running
average written every 50 ps; costs almost nothing.)

    eta = V / (kB T) * integral_0^t <P_ab(0) P_ab(t')> dt'   averaged over xy, xz, yz

    python viscosity_gk.py gk_acf.dat --volume-A3 104000 --plateau-ps 20 40

The running integral should rise and level off; the value is its mean over --plateau-ps. Check the plateau in
gk_integral.csv: if it keeps drifting, the number is not converged. A single 50 ns run gives roughly +-20-30%.
Units assume LAMMPS 'units real' (pressure in atm, timestep in fs).
"""
import argparse, csv
import numpy as np

ATM = 101325.0; KB = 1.380649e-23
ap = argparse.ArgumentParser()
ap.add_argument("acf"); ap.add_argument("--volume-A3", type=float, required=True, help="box volume (NVT: constant)")
ap.add_argument("--T", type=float, default=298.15); ap.add_argument("--timestep-fs", type=float, default=2.0)
ap.add_argument("--plateau-ps", type=float, nargs=2, default=[20.0, 40.0])
ap.add_argument("--out", default="gk_integral.csv")
a = ap.parse_args()

blocks, cur = [], None
for line in open(a.acf):
    if line.startswith("#"): continue
    p = line.split()
    if len(p) == 2: cur = []; blocks.append(cur)
    elif p: cur.append([float(x) for x in p])
B = np.array(blocks[-1])                       # last block = running average over the whole run
lag_fs = B[:, 1] * a.timestep_fs; C = B[:, 3:6].mean(1) * ATM**2      # Pa^2
t = lag_fs * 1e-15
integ = np.concatenate([[0], np.cumsum(0.5 * (C[1:] + C[:-1]) * np.diff(t))])
eta = a.volume_A3 * 1e-30 / (KB * a.T) * integ * 1e3                 # mPa s
m = (lag_fs / 1e3 >= a.plateau_ps[0]) & (lag_fs / 1e3 <= a.plateau_ps[1])
with open(a.out, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["lag_ps", "acf_norm", "eta_mPas"])
    for x, c, e in zip(lag_fs / 1e3, C / C[0], eta): w.writerow([x, c, e])
print(f"{len(blocks)} output blocks; using the last. eta = {eta[m].mean():.3f} mPa s "
      f"(mean over {a.plateau_ps[0]}-{a.plateau_ps[1]} ps; range there {eta[m].min():.3f}-{eta[m].max():.3f}). "
      f"Curve: {a.out}")