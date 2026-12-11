#!/usr/bin/env python3
"""
Pass-1 MSD fit-window test (12 Dec 2026). Reads npz/ from msd_dump.py.
  (a) log-log local exponent alpha(t) = dln MSD / dln t on every pass-1 run (5 ns NPT, 60-box, analysed from 1 ns):
      alpha = 1 means diffusive. Report-BO runs (rep_*) + atom-only finals and x* seeds NPT (p1_*).
  (b) pass-1 D with candidate fit windows vs the same model's long NVT reference (ref_*: 20 ns NVT for the atom-only
      finals, fit 1-7.6 ns; 100 ns NVT for the x* seeds, fit 1-39.6 ns = standing convention 1 ns - 0.4 x run).
Raw D (no YH): pass-1 and reference boxes are the same size, so the YH shift is common and cancels in the comparison.
"""
import glob, os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

SP = ("Li", "PF6", "EC", "DMC")
def D(t, m, a, b):
    k = (t >= a * 1e3) & (t <= b * 1e3); return np.polyfit(t[k], m[k], 1)[0] / 6 * 1e-20 / 1e-12 * 1e10   # 1e-10 m2/s
def alpha(t, m, tc, f=1.25):
    k = (t >= tc / f * 1e3) & (t <= tc * f * 1e3); return np.polyfit(np.log(t[k]), np.log(m[k]), 1)[0]

out = []; p = lambda s="": (print(s), out.append(s))
p1 = sorted(glob.glob("npz/rep_*.npz") + glob.glob("npz/p1_*.npz"))
TC = (0.1, 0.25, 0.5, 1.0, 1.3, 1.6, 2.0)
p(f"(a) local log-log exponent alpha(t) over {len(p1)} pass-1 runs (5 ns NPT, analysed 1-5 ns): median [min-max]")
p("   t (ns)   " + "".join(f"{tc:>16g}" for tc in TC))
A = {}
for s in SP:
    A[s] = np.array([[alpha(z["t_ps"], z[s], tc) for tc in TC] for z in map(np.load, p1)])
    p(f"   {s:6s}   " + "".join(f"{np.median(A[s][:, j]):7.3f} [{A[s][:, j].min():.2f}-{A[s][:, j].max():.2f}]" for j in range(len(TC))))

pairs = sorted(os.path.basename(f)[4:-4] for f in glob.glob("npz/ref_*.npz") if os.path.exists(f"npz/p1_{os.path.basename(f)[4:]}"))
WIN = [(0.25, 1.6), (0.5, 1.6), (1.0, 1.6), (0.5, 2.0), (1.0, 2.0), (0.5, 2.5), (1.0, 2.5)]
p(f"\n(b) pass-1 D vs long-NVT reference, {len(pairs)} models: mean % diff (RMS %) per fit window; current = 1.0-1.6")
p("   window     " + "".join(f"{s:>16s}" for s in SP) + "      all-species RMS")
ref = {}
for q in pairs:
    z = np.load(f"npz/ref_{q}.npz"); t = z["t_ps"]; e = 0.4 * t[-1] / 1e3
    ref[q] = {s: D(t, z[s], 1.0, e) for s in SP}
rows = []
for a, b in WIN:
    d = {s: np.array([100 * (D(np.load(f"npz/p1_{q}.npz")["t_ps"], np.load(f"npz/p1_{q}.npz")[s], a, b) / ref[q][s] - 1) for q in pairs]) for s in SP}
    allr = np.sqrt(np.mean(np.concatenate([d[s] ** 2 for s in SP])))
    p(f"   {a:4g}-{b:<4g}   " + "".join(f"{d[s].mean():+7.1f} ({np.sqrt(np.mean(d[s] ** 2)):4.1f})  " for s in SP) + f"   {allr:5.1f}")
    rows.append((a, b, d))
p("\n   per model, current window 1.0-1.6 (% diff Li / PF6 / EC / DMC):")
d = dict(((a, b), dd) for a, b, dd in rows)[(1.0, 1.6)]
for i, q in enumerate(pairs): p(f"   {q:8s} " + "  ".join(f"{d[s][i]:+6.1f}" for s in SP))

# figure: alpha(t) median + range, current window shaded
fig, ax = plt.subplots(figsize=(7, 4.2), constrained_layout=True)
tt = np.geomspace(0.05, 2.0, 30)
for s, c in zip(SP, ("#257de0", "#f47230", "#00b894", "#8e44ad")):
    al = np.array([[alpha(z["t_ps"], z[s], tc) for tc in tt] for z in map(np.load, p1)])
    ax.plot(tt, np.median(al, 0), color=c, lw=2, label=s); ax.fill_between(tt, al.min(0), al.max(0), color=c, alpha=0.15, lw=0)
ax.axhline(1, color="#1f1f1f", lw=1, ls="--"); ax.axvspan(1.0, 1.6, color="#e6e6e6", zorder=0)
ax.set_xscale("log"); ax.set_xlabel("lag (ns)"); ax.set_ylabel("local exponent  d ln MSD / d ln t")
ax.set_title(f"Pass-1 MSD exponent, {len(p1)} runs (5 ns NPT; band = min-max; grey = current fit 1.0-1.6 ns)", fontsize=9, loc="left")
ax.legend(frameon=False); ax.grid(color="#eeeeee"); fig.savefig("msd_alpha.png", dpi=140)
open("FINAL-msd-window.txt", "w").write(__doc__ + "\n" + "\n".join(out) + "\n")
print("wrote FINAL-msd-window.txt, msd_alpha.png")
