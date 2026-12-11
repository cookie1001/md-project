"""
gk.py -- Green-Kubo shear viscosity from the block correlation files written by templates/nvt/viscosity.lmp, analysed by
the time-decomposition method of Zhang, Otani & Maginn, JCTC 11, 3537 (2015), as recommended in Maginn et al.,
LiveCoMS 1, 6324 (2019):
  1. each 2 ns block k gives a running integral eta_k(t) = V/(kB T) * int_0^t C_k(t') dt'   (C = mean of 5 shear components)
  2. eta(t) = mean over blocks, sigma(t) = SD over blocks
  3. cutoff t_cut = first t > 2 ps where sigma(t) >= 0.4 eta(t)  (beyond it the tail is noise)
  4. b from sigma(t) ~ A t^b (2 ps .. t_cut); fit eta(t) on 2 ps .. t_cut with weights 1/t^b to the double exponential
       eta(t) = A [alpha tau1 (1 - exp(-t/tau1)) + (1 - alpha) tau2 (1 - exp(-t/tau2))]
     eta = A [alpha tau1 + (1 - alpha) tau2]  (t -> infinity)
  5. uncertainty: bootstrap over blocks (steps 2-4 repeated)
Checks: fit vs raw eta(t_cut) agreement, and whether eta(t) is still rising just before t_cut. A plot shows all of it.
Pass 3 pools pass-2 and pass-3 blocks (all are 2 ns blocks of the same run).
"""
import warnings
import numpy as np
from scipy.optimize import curve_fit

KB, ATM = 1.380649e-23, 101325.0


def read_blocks(path):
    """All complete blocks of one fix ave/correlate file (ave one): list of arrays [Index, TimeDelta, Ncount, c1..c5]."""
    blocks, cur = [], None
    for line in open(path):
        if line.startswith("#"): continue
        p = line.split()
        if len(p) == 2:
            cur = []; blocks.append(cur); continue
        cur.append([float(x) for x in p])
    return [np.array(b) for b in blocks if len(b) and np.array(b)[0, 2] > 0]


def _dexp(t, A, al, t1, t2):
    return A * (al * t1 * (1 - np.exp(-t / t1)) + (1 - al) * t2 * (1 - np.exp(-t / t2)))


def _tdm(E, t, tmin=2.0, frac=0.4):
    """E: (n_blocks, n_t) running integrals (mPa s), t in ps -> (eta_inf, t_cut, b, mean, sd, fit params)."""
    m, s = E.mean(0), E.std(0, ddof=1)
    late = (t > tmin) & (s >= frac * np.abs(m))
    i_cut = int(np.argmax(late)) if late.any() else len(t) - 1
    t_cut = t[i_cut]
    w = (t >= tmin) & (t <= t_cut) & (s > 0)
    b = np.polyfit(np.log(t[w]), np.log(s[w]), 1)[0] if w.sum() > 5 else 0.5
    k = (t >= tmin) & (t <= t_cut)
    g = max(m[i_cut], 1e-6); p0 = [g / (0.5 * 0.5 + 0.5 * 50.0), 0.5, 0.5, 50.0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p, _ = curve_fit(_dexp, t[k], m[k], p0=p0, sigma=t[k] ** b, bounds=([0, 0, 1e-3, 1e-2], [np.inf, 1, 1e3, 1e5]), maxfev=20000)
    A, al, t1, t2 = p
    return A * (al * t1 + (1 - al) * t2), t_cut, b, m, s, p


def eta_gk(files, V_A3, T, dt_fs=2.0, plot=None, n_boot=200, seed=0):
    """Viscosity (mPa s) from one or more block files. Returns a dict of report values (nan + flag if it cannot fit)."""
    B = [blk for f in files for blk in read_blocks(f)]
    if B:   # drop partial blocks: LAMMPS writes one at the first step of each run (step 0, and the pass-3 restart step)
        full = max(b[0, 2] for b in B); B = [b for b in B if b[0, 2] >= 0.9 * full]
    out = {"eta_gk_nblocks": len(B)}
    if len(B) < 3:
        out["eta_gk_flag"] = f"only {len(B)} complete block(s); need >= 3"; return out
    n = min(len(b) for b in B)
    t = B[0][:n, 1] * dt_fs * 1e-3                                       # ps
    pref = ATM ** 2 * V_A3 * 1e-30 / (KB * T) * 1e-12 * 1e3               # atm^2 * ps -> mPa s
    E = np.array([np.concatenate([[0.0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(t))]) * pref
                  for c in (b[:n, 3:8].mean(1) for b in B)])
    tmin = 2.0 if t[-1] >= 20 else 0.1 * t[-1]                           # 2 ps (guide); shorter only for test windows
    try:
        eta, t_cut, b, m, s, p = _tdm(E, t, tmin)
    except Exception as e:                                                # noqa: BLE001 - report, never crash an analysis
        out["eta_gk_flag"] = f"fit failed: {e}"; return out
    rng = np.random.default_rng(seed); bs = []
    for _ in range(n_boot):
        try: bs.append(_tdm(E[rng.integers(0, len(E), len(E))], t, tmin)[0])
        except Exception: pass                                            # noqa: BLE001
    i_cut = int(np.searchsorted(t, t_cut)); raw = float(m[i_cut])
    rise = (m[i_cut] - m[int(np.searchsorted(t, 0.8 * t_cut))]) / max(abs(m[i_cut]), 1e-12)
    flags = []
    if abs(eta - raw) / max(abs(eta), 1e-12) > 0.10: flags.append(f"fit {eta:.2f} vs raw eta(t_cut) {raw:.2f} differ >10%")
    if rise > 0.05: flags.append(f"eta(t) still rising before t_cut (+{100 * rise:.0f}% over the last 20%)")
    out.update(eta_gk_mPas=float(eta), eta_gk_se=float(np.std(bs, ddof=1)) if len(bs) > 10 else float("nan"),
               eta_gk_tcut_ps=float(t_cut), eta_gk_at_tcut=raw, eta_gk_b=float(b), eta_gk_flag="; ".join(flags))
    if plot:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.2), constrained_layout=True)
        ax.fill_between(t, m - s, m + s, color="#257de0", alpha=0.15, lw=0, label="mean +- SD over blocks")
        ax.plot(t, m, color="#257de0", lw=1.5, label=f"running integral, {len(B)} blocks")
        tt = np.linspace(0, t[-1], 500); ax.plot(tt, _dexp(tt, *p), color="#f47230", lw=1.5, ls="--",
                                                 label=f"double-exp fit -> {eta:.2f} +- {out['eta_gk_se']:.2f} mPa s")
        ax.axvline(t_cut, color="#1f1f1f", lw=1, ls=":", label=f"t_cut {t_cut:.0f} ps (SD = 0.4 eta)")
        ax.axhline(4.88, color="#6b6b6b", lw=1, label="expt 4.88 (uchida2021)")
        ax.set_xlabel("integration time (ps)"); ax.set_ylabel("eta (mPa s)"); ax.set_ylim(bottom=0)
        ax.set_title("Green-Kubo viscosity, time decomposition" + (f"  [{out['eta_gk_flag']}]" if out["eta_gk_flag"] else ""),
                     fontsize=9, loc="left")
        ax.legend(frameon=False, fontsize=8); ax.grid(color="#eeeeee"); fig.savefig(plot, dpi=130); plt.close(fig)
    return out
