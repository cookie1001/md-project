#!/usr/bin/env python3
"""
onsager.py -- collective transport from NVT production dumps (one per replicate):
Onsager transport coefficients, conductivity, ionicity, transference number, self-diffusion, and a check on
centre-of-mass drift.

Everything is in the frame of the whole system's centre of mass (barycentric frame), which is the frame the Onsager
formulas assume. The system COM is computed every frame from ALL atoms with their masses.

    python onsager.py s1/dump.prod.lammpstrj s2/dump.prod.lammpstrj ... \
        --data s1/data.nvt_start.lmp --cation-sel "type 10" --anion-sel "type 8" --start-step 0 --out onsager

  --data must carry the SCALED charges (data.nvt_start.lmp written by the NPT run); the charges used are printed.
  --anion-sel picks ONE atom per anion (P) -- PF6 is symmetric so P sits at the anion's centre of mass.
  Each dump may have its own data file (--data accepts one file per dump, or one shared file).

Definitions, with X_i(t) = sum over ions of species i of r(t) - N_i * R_com(t):
  Z_ij(tau)   = < [X_i(t+tau)-X_i(t)] . [X_j(t+tau)-X_j(t)] >            (collective cross-displacement, A^2)
  L_ij        = slope(Z_ij) / (6 kB T V)                                (Onsager coefficient)
  sigma       = e^2 / (6 kB T V) * sum_ij q_i q_j slope(Z_ij)           (conductivity)
  sigma_NE    = e^2 / (kB T V) * (N+ q+^2 D+ + N- q-^2 D-)              (Nernst-Einstein, no correlations)
  ionicity    = sigma / sigma_NE      (charge scale cancels: same q in both)
  t+ (Onsager)= (q+^2 s++ + q+ q- s+-) / (q+^2 s++ + q-^2 s-- + 2 q+ q- s+-)
  t+ (D-based)= D+ / (D+ + D-)        (ignores correlations; for comparison with NMR-style estimates)
  Distinct parts: s_ii(distinct) = s_ii - N_i * 6 D_i  (correlations between DIFFERENT ions of the same species)
No Yeh-Hummer correction is applied to anything here (D is reported uncorrected so the ionicity is self-consistent).
"""
import argparse, csv, os, sys
import numpy as np
import MDAnalysis as mda

KB = 1.380649e-23; E = 1.602176634e-19

ap = argparse.ArgumentParser()
ap.add_argument("dumps", nargs="+")
ap.add_argument("--data", nargs="+", required=True, help="one data file shared by all dumps, or one per dump")
ap.add_argument("--cation-sel", default="type 10"); ap.add_argument("--anion-sel", default="type 8")
ap.add_argument("--start-step", type=int, default=0, help="discard frames before this step (0 for a production run)")
ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--timestep-fs", type=float, default=2.0, help="MD timestep; frame spacing = dump interval x this")
ap.add_argument("--T", type=float, default=298.15)
ap.add_argument("--fit-start-ns", type=float, default=1.0)
ap.add_argument("--fit-end-ns", type=float, default=10.0, help="collective MSDs get noisy fast: keep this well under the run length")
ap.add_argument("--self-fit-end-frac", type=float, default=0.4, help="self-diffusion fit end, fraction of the curve")
ap.add_argument("--out", default="onsager")
a = ap.parse_args()
if len(a.data) not in (1, len(a.dumps)): sys.exit("--data: give one file, or one per dump")
os.makedirs(a.out, exist_ok=True)


def msd_fft(x):
    """Time-origin-averaged MSD of a (T, 3) series via FFT (the standard O(T log T) algorithm)."""
    T = len(x); d = np.square(x).sum(1); d = np.append(d, 0.0)
    s2 = np.zeros(T)
    for k in range(x.shape[1]):
        F = np.fft.fft(x[:, k], n=2 * T)
        s2 += np.fft.ifft(F * F.conjugate())[:T].real
    s2 /= (T - np.arange(T))
    q = 2 * d.sum(); s1 = np.zeros(T)
    for m in range(T):
        q -= d[m - 1] + d[T - m]; s1[m] = q / (T - m)
    return s1 - 2 * s2


def slope(t_ps, y, t0_ns, t1_ns):
    m = (t_ps >= t0_ns * 1e3) & (t_ps <= t1_ns * 1e3)
    if m.sum() < 5: sys.exit(f"fit window {t0_ns}-{t1_ns} ns has <5 points")
    return np.polyfit(t_ps[m], y[m], 1)[0] * 1e-8      # A^2/ps -> m^2/s


def run_one(dump, data):
    u = mda.Universe(data, dump, topology_format="DATA", format="LAMMPSDUMP")
    cat, an = u.select_atoms(a.cation_sel), u.select_atoms(a.anion_sel)
    if len(cat) == 0 or len(an) == 0: sys.exit("cation/anion selection matched nothing")
    q_c = float(cat.charges[0]); q_a = float(sum(r.atoms.charges.sum() for r in an.residues) / len(an.residues))
    step0 = u.trajectory[0].data["step"]; dstep = u.trajectory[1].data["step"] - step0
    dt_ps = dstep * a.timestep_fs / 1000 * a.stride
    f0 = max(0, -(-(a.start_step - step0) // dstep))
    m = u.atoms.masses; M = m.sum(); Nc, Na = len(cat), len(an)
    Xc, Xa, Rc, Ra, com, vol = [], [], [], [], [], []
    for ts in u.trajectory[f0::a.stride]:
        R = (u.atoms.positions * m[:, None]).sum(0) / M
        pc, pa = cat.positions, an.positions
        Xc.append(pc.sum(0) - Nc * R); Xa.append(pa.sum(0) - Na * R)
        Rc.append(pc - R); Ra.append(pa - R); com.append(R); vol.append(np.prod(ts.dimensions[:3]))
    Xc, Xa, Rc, Ra, com = map(np.asarray, (Xc, Xa, Rc, Ra, com))
    V = float(np.mean(vol)) * 1e-30; n = len(Xc); t = np.arange(n) * dt_ps

    Zcc, Zaa = msd_fft(Xc), msd_fft(Xa); Zca = 0.5 * (msd_fft(Xc + Xa) - Zcc - Zaa)
    self_c = np.mean([msd_fft(Rc[:, i]) for i in range(Nc)], 0)
    self_a = np.mean([msd_fft(Ra[:, i]) for i in range(Na)], 0)

    s_end = min(a.fit_end_ns, 0.5 * t[-1] / 1e3)
    scc, saa, sca = (slope(t, z, a.fit_start_ns, s_end) for z in (Zcc, Zaa, Zca))
    se = a.self_fit_end_frac * t[-1] / 1e3
    Dc, Da = slope(t, self_c, a.fit_start_ns, se) / 6, slope(t, self_a, a.fit_start_ns, se) / 6

    pre = 1 / (6 * KB * a.T * V)
    num = q_c**2 * scc + q_a**2 * saa + 2 * q_c * q_a * sca
    sigma = E**2 * pre * num
    sigma_full = E**2 * pre * (scc + saa - 2 * sca)                     # same dynamics, nominal +-1 charges
    sigma_ne = E**2 / (KB * a.T * V) * (Nc * q_c**2 * Dc + Na * q_a**2 * Da)
    drift = np.linalg.norm(com - com[0], axis=1)
    res = dict(dump=dump, n_frames=n, dt_ps=dt_ps, length_ns=t[-1] / 1e3, q_cation=q_c, q_anion=q_a, V_nm3=V * 1e27,
               D_cation=Dc, D_anion=Da,
               L_pp=pre * scc, L_mm=pre * saa, L_pm=pre * sca,
               L_pp_distinct=pre * (scc - Nc * 6 * Dc), L_mm_distinct=pre * (saa - Na * 6 * Da),
               sigma_mS_cm=sigma * 10, sigma_full_charge_mS_cm=sigma_full * 10, sigma_NE_mS_cm=sigma_ne * 10,
               ionicity=sigma / sigma_ne,
               t_plus_onsager=(q_c**2 * scc + q_c * q_a * sca) / num, t_plus_D=Dc / (Dc + Da),
               com_drift_max_A=float(drift.max()), com_drift_end_A=float(drift[-1]),
               fit_ns=f"{a.fit_start_ns}-{s_end:g}")
    tag = os.path.basename(os.path.dirname(os.path.abspath(dump))) or "run"
    with open(f"{a.out}/curves_{tag}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["lag_ps", "Z_pp", "Z_mm", "Z_pm", "msd_self_cation", "msd_self_anion"])
        for row in zip(t, Zcc, Zaa, Zca, self_c, self_a): w.writerow([f"{v:.6g}" for v in row])
    return tag, res


results = []
for i, d in enumerate(a.dumps):
    data = a.data[0] if len(a.data) == 1 else a.data[i]
    print(f"--- {d}  (data {data})", flush=True)
    tag, r = run_one(d, data); results.append((tag, r))
    print(f"    {r['n_frames']} frames x {r['dt_ps']:g} ps = {r['length_ns']:.1f} ns | q+ {r['q_cation']:+.3f} q- {r['q_anion']:+.3f}"
          f" | sigma {r['sigma_mS_cm']:.2f} mS/cm | ionicity {r['ionicity']:.3f} | t+ {r['t_plus_onsager']:.3f}"
          f" | COM drift max {r['com_drift_max_A']:.2f} A")

keys = [k for k in results[0][1] if isinstance(results[0][1][k], float)]
with open(f"{a.out}/onsager_runs.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["run"] + list(results[0][1].keys()))
    for tag, r in results: w.writerow([tag] + list(r.values()))

n = len(results)
print(f"\n=== {n} run(s): mean +- standard error over runs (sd/sqrt(n)) ===")
show = ["D_cation", "D_anion", "sigma_mS_cm", "sigma_full_charge_mS_cm", "sigma_NE_mS_cm", "ionicity",
        "t_plus_onsager", "t_plus_D", "L_pp", "L_mm", "L_pm", "L_pp_distinct", "L_mm_distinct", "com_drift_max_A"]
with open(f"{a.out}/onsager_summary.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["quantity", "mean", "se", "sd", "n"])
    for k in show:
        v = np.array([r[k] for _, r in results]); sd = v.std(ddof=1) if n > 1 else np.nan
        se = sd / np.sqrt(n) if n > 1 else np.nan
        w.writerow([k, v.mean(), se, sd, n])
        print(f"{k:26s} {v.mean():12.4e}  +- {se:.2e}" + (f"  ({100 * se / abs(v.mean()):.0f}%)" if n > 1 and v.mean() else ""))
print(f"\nL_ij = slope/(6 kB T V) in SI units, summed over ions (not per mole). Curves for R: {a.out}/curves_*.csv")
print("Conductivity uses the scaled charges in --data; sigma_full_charge uses +-1 with the same dynamics.")