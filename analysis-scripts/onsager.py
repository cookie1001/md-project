#!/usr/bin/env python3
"""
onsager.py -- collective transport from NVT production dumps (one per replicate):
Onsager transport coefficients, conductivity, ionicity, transference number, current fraction, self-diffusion,
plus diagnostic plots and CSVs of every curve.


MAJOR NOTE: this script has L_pm positive, whereas the original Onsager paper has it the other way around. 
Here we define L_pm as the slope of <[X_i(t+tau)-X_i(t)] . [X_j(t+tau)-X_j(t)]>, 
which is positive for oppositely charged ions. This is the same sign convention as in the LAMMPS compute msd/onsager command, 
and it makes the conductivity formula sigma = e^2 (q_i q_j L_ij) work out with a positive contribution from cation-anion correlations.


Everything is in the frame of the whole system's centre of mass (barycentric frame), which is the frame the Onsager
formulas assume. The system COM is computed every frame from ALL atoms with their masses.
--frame solvent instead uses the COM of all non-ion atoms (solvent-fixed frame), the frame in which Shao & Zhang
(J. Chem. Phys. 158, 161104, 2023) derive rho+ (their Eq. 14 is algebraically the rho+ below). The "COM drift" reported is
then the solvent COM drift. Default stays barycentric (the more common choice in the literature).

    python onsager.py s1/dump.prod.lammpstrj s2/dump.prod.lammpstrj ... \
        --data s1/data.nvt_start.lmp --cation-sel "type 10" --anion-sel "type 8" --start-step 0 --out onsager

  --data must carry the charges the simulation actually ran with (for a scaled-charge model: the data file written
    by write_data AFTER scaling). The charges used are printed, and a warning is given if they are exactly +-1.
  --anion-sel picks ONE atom per anion (P) -- PF6 is symmetric so P sits at the anion's centre of mass.
  Each dump may have its own data file (--data accepts one file per dump, or one shared file). The atom types in the
    first dump frame are checked against the data file, so a shared data file with a different atom order is caught.
  The dump must contain unwrapped coordinates (xu yu zu) or image flags (ix iy iz); wrapped-only dumps are refused.

Definitions, with X_i(t) = sum over ions of species i of r(t) - N_i * R_com(t):
  Z_ij(tau)   = < [X_i(t+tau)-X_i(t)] . [X_j(t+tau)-X_j(t)] >            (collective cross-displacement, A^2)
  L_ij        = slope(Z_ij) / (6 kB T V)                                (Onsager coefficient)
  sigma_ij    = e^2 q_i q_j L_ij ;  sigma = s++ + s-- + 2 s+-            (conductivity and its parts)
  sigma_NE    = e^2 / (kB T V) * (N+ q+^2 D+ + N- q-^2 D-)              (Nernst-Einstein, no correlations)
  ionicity    = sigma / sigma_NE
  t+ (Onsager)= (s++ + s+-) / sigma                                      (transference number)
  rho+        = (s++ s-- - s+-^2) / (s-- sigma)                          (steady-state current fraction: what
                                                                          potentiostatic polarisation measures)
  t+ (D-based)= D+ / (D+ + D-)        (ignores correlations; for comparison with NMR-style estimates)
  Distinct parts: L_ii(distinct) = L_ii - N_i * 6 D_i / (6 kB T V)  (correlations between DIFFERENT ions of a species)
Self-diffusion is fitted over the SAME window as the collective curves by default, so that ionicity and the distinct
parts are not mixing fit windows. No Yeh-Hummer correction is applied unless --yh-eta is given.

--yh-eta <viscosity, Pa s> additionally reports the Yeh-Hummer-corrected values of the quantities built from SELF-diffusion:
  D_yh        = D + xi kB T / (6 pi eta L),  xi = 2.837297, L = V^(1/3)      (Yeh & Hummer, J. Phys. Chem. B 108, 15873 (2004))
  sigma_NE_yh, ionicity_yh = sigma / sigma_NE_yh, t_plus_D_yh
Collective quantities (sigma, L_ij, t+ Onsager, rho+) are left as they are: total conductivity is essentially box-size
independent (like/unlike-charge hydrodynamic terms cancel; Diddens & Heuer 2023, arXiv 2302.10330), and the
individual L_ij's finite-size behaviour is not a plain YH shift. So the distinct parts are also left uncorrected
(correcting only their self part would mix a corrected and an uncorrected term).
eta should be the MODEL's viscosity; the experimental value is a fair stand-in only if the model's dynamics are close
to experiment. The _yh columns are appended after "frame", so existing CSV columns keep their positions.

Summary: per-run mean +- standard error, and for the ratios (ionicity, t+, rho+) also the ratio of the run-averaged
slopes +- jackknife standard error. The ratio-of-means value is the better estimate: per-run ratios divide by a noisy
denominator, which biases their average.
"""
import argparse, csv, os, sys
import numpy as np
import MDAnalysis as mda
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KB = 1.380649e-23; E = 1.602176634e-19
C_CAT, C_AN, C_X, INK, INK2 = "#257de0", "#f47230", "#00b894", "#1f1f1f", "#6b6b6b"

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
ap.add_argument("--self-fit-end-ns", type=float, default=None, help="self-diffusion fit end (default: same as the collective fit)")
ap.add_argument("--smooth-ps", type=float, default=250.0, help="moving-average width for the running-slope plots")
ap.add_argument("--no-plots", action="store_true")
ap.add_argument("--frame", choices=("barycentric", "solvent"), default="barycentric",
                help="reference frame for ALL displacements: barycentric = whole-system centre of mass (default, standard); "
                     "solvent = centre of mass of every atom NOT in a cation/anion molecule (solvent-fixed frame, as in "
                     "Shao & Zhang, J. Chem. Phys. 158, 161104 (2023) for rho+). Conductivity is frame-independent; "
                     "L_ij, t+ and rho+ are not.")
ap.add_argument("--yh-eta", type=float, default=None,
                help="viscosity (Pa s) for Yeh-Hummer-corrected self-D, sigma_NE, ionicity and D-based t+ (extra _yh columns); "
                     "off by default. Collective quantities are never corrected (see docstring)")
ap.add_argument("--out", default="onsager")
a = ap.parse_args()
if len(a.data) not in (1, len(a.dumps)): sys.exit("--data: give one file, or one per dump")
os.makedirs(a.out, exist_ok=True)


# ---------------------------------------------------------------- numerics
def msd_fft(x):
    """Time-origin-averaged MSD of a (T, ..., 3) series via FFT; returns (T, ...).
    Same algorithm as tidynamics.msd / MDAnalysis EinsteinMSD(fft=True), vectorised over the middle axes."""
    T = x.shape[0]; lag = np.arange(T); norm = (T - lag).reshape((T,) + (1,) * (x.ndim - 2))
    F = np.fft.rfft(x, n=2 * T, axis=0)
    s2 = np.fft.irfft(F * F.conj(), n=2 * T, axis=0)[:T].sum(-1) / norm
    d = np.square(x).sum(-1)
    c = np.concatenate([np.zeros((1,) + d.shape[1:]), np.cumsum(d, 0)])     # c[k] = sum of d[:k]
    s1 = (c[T - lag] + c[T] - c[lag]) / norm
    return s1 - 2 * s2


def fit(t_ps, y, t0_ns, t1_ns):
    """Straight-line fit over [t0, t1] ns. Returns (slope in m^2/s, slope A^2/ps, intercept A^2)."""
    m = (t_ps >= t0_ns * 1e3) & (t_ps <= t1_ns * 1e3)
    if m.sum() < 5: sys.exit(f"fit window {t0_ns}-{t1_ns} ns has <5 points")
    k, b = np.polyfit(t_ps[m], y[m], 1)
    return k * 1e-8, k, b                                                    # A^2/ps -> m^2/s


def running_slope(t_ps, y, width_ps):
    """Local d(y)/dt, smoothed with a moving average. Flat = diffusive regime."""
    g = np.gradient(y, t_ps); w = max(1, int(round(width_ps / (t_ps[1] - t_ps[0]))))
    return np.convolve(g, np.ones(w) / w, mode="same")


def derived(scc, saa, sca, Dc, Da, V, Nc, Na, qc, qa):
    """All transport quantities from slopes (m^2/s), D (m^2/s), volume (m^3), counts and charges."""
    pre = 1 / (6 * KB * a.T * V)
    Lpp, Lmm, Lpm = pre * scc, pre * saa, pre * sca
    spp, smm, spm = qc * qc * Lpp, qa * qa * Lmm, qc * qa * Lpm                # charge-weighted parts (/e^2)
    tot = spp + smm + 2 * spm
    sigma = E**2 * tot
    sigma_ne = E**2 / (KB * a.T * V) * (Nc * qc**2 * Dc + Na * qa**2 * Da)
    return dict(D_cation=Dc, D_anion=Da,
                sigma_mS_cm=sigma * 10, sigma_full_charge_mS_cm=E**2 * (Lpp + Lmm - 2 * Lpm) * 10,
                sigma_NE_mS_cm=sigma_ne * 10, ionicity=sigma / sigma_ne,
                t_plus_onsager=(spp + spm) / tot, rho_plus=(spp * smm - spm**2) / (smm * tot), t_plus_D=Dc / (Dc + Da),
                L_pp=Lpp, L_mm=Lmm, L_pm=Lpm,
                L_pp_distinct=pre * (scc - Nc * 6 * Dc), L_mm_distinct=pre * (saa - Na * 6 * Da), **yh_terms(sigma, Dc, Da, V, Nc, Na, qc, qa))


YH_KEYS = ["yh_shift", "D_cation_yh", "D_anion_yh", "sigma_NE_yh_mS_cm", "ionicity_yh", "t_plus_D_yh"]
def yh_terms(sigma, Dc, Da, V, Nc, Na, qc, qa):
    """Yeh-Hummer-corrected self-D and the quantities built from it (only with --yh-eta)."""
    if a.yh_eta is None: return {}
    sh = KB * a.T * 2.837297 / (6 * np.pi * a.yh_eta * V ** (1 / 3))
    Dcy, Day = Dc + sh, Da + sh
    ne = E**2 / (KB * a.T * V) * (Nc * qc**2 * Dcy + Na * qa**2 * Day)
    return dict(yh_shift=sh, D_cation_yh=Dcy, D_anion_yh=Day, sigma_NE_yh_mS_cm=ne * 10, ionicity_yh=sigma / ne,
                t_plus_D_yh=Dcy / (Dcy + Day))


# ---------------------------------------------------------------- input checks
def read_first_frame(dump):
    """Column names and the first frame's id -> type map, read straight from the dump."""
    with open(dump) as f:
        n = None
        for line in f:
            if line.startswith("ITEM: NUMBER OF ATOMS"): n = int(next(f))
            elif line.startswith("ITEM: ATOMS"):
                cols = line.split()[2:]
                rows = [next(f).split() for _ in range(n)]
                break
        else: sys.exit(f"{dump}: no ITEM: ATOMS block found")
    types = {int(r[cols.index("id")]): r[cols.index("type")] for r in rows} if {"id", "type"} <= set(cols) else None
    return cols, types


def open_universe(dump, data):
    cols, dump_types = read_first_frame(dump)
    if {"xu", "yu", "zu"} <= set(cols): kw = dict(lammps_coordinate_convention="unwrapped")
    elif {"ix", "iy", "iz"} <= set(cols): kw = dict(unwrap_images=True)
    else: sys.exit(f"{dump}: only wrapped coordinates (no xu/yu/zu, no ix/iy/iz) -- MSDs would be meaningless")
    u = mda.Universe(data, dump, topology_format="DATA", format="LAMMPSDUMP", **kw)
    if dump_types is not None:
        bad = sum(dump_types.get(int(i)) != str(t) for i, t in zip(u.atoms.ids, u.atoms.types))
        if bad: sys.exit(f"{dump}: {bad} atoms have a different type in the dump than in {data} -- wrong data file for this run")
    else: print("    (dump has no id/type columns; atom order vs data file not checked)")
    return u


# ---------------------------------------------------------------- one replicate
def run_one(dump, data):
    u = open_universe(dump, data)
    cat, an = u.select_atoms(a.cation_sel), u.select_atoms(a.anion_sel)
    if len(cat) == 0 or len(an) == 0: sys.exit("cation/anion selection matched nothing")
    # net ion charge = sum over each ion's molecule (for Drude models the Li core alone is not the ion's charge;
    # for non-polar models Li is a one-atom molecule, so this equals the Li atom's charge)
    q_c = float(sum(r.atoms.charges.sum() for r in cat.residues) / len(cat.residues))
    q_a = float(sum(r.atoms.charges.sum() for r in an.residues) / len(an.residues))
    if abs(abs(q_c) - 1) < 1e-6:
        print("    WARNING: cation charge is exactly +1. If this model uses scaled charges, --data is the wrong file.")
    step0 = u.trajectory[0].data["step"]; dstep = u.trajectory[1].data["step"] - step0
    dt_ps = dstep * a.timestep_fs / 1000 * a.stride
    f0 = max(0, -(-(a.start_step - step0) // dstep))
    Nc, Na = len(cat), len(an)
    if a.frame == "solvent":   # frame atoms = everything outside the ions' own molecules
        ref = u.atoms - cat.residues.atoms - an.residues.atoms
        if len(ref) == 0: sys.exit("--frame solvent: no non-ion atoms found")
    else:
        ref = u.atoms
    m = ref.masses; M = m.sum()
    Xc, Xa, Rc, Ra, com, vol = [], [], [], [], [], []
    for ts in u.trajectory[f0::a.stride]:
        R = (ref.positions * m[:, None]).sum(0) / M
        pc, pa = cat.positions, an.positions
        Xc.append(pc.sum(0) - Nc * R); Xa.append(pa.sum(0) - Na * R)
        Rc.append(pc - R); Ra.append(pa - R); com.append(R); vol.append(np.prod(ts.dimensions[:3]))
    Xc, Xa, Rc, Ra, com = (np.asarray(v, dtype=np.float64) for v in (Xc, Xa, Rc, Ra, com))
    V = float(np.mean(vol)) * 1e-30; n = len(Xc); t = np.arange(n) * dt_ps; L_ns = t[-1] / 1e3

    Zcc, Zaa = msd_fft(Xc), msd_fft(Xa); Zca = 0.5 * (msd_fft(Xc + Xa) - Zcc - Zaa)
    self_c, self_a = msd_fft(Rc).mean(1), msd_fft(Ra).mean(1)

    s_end = min(a.fit_end_ns, 0.5 * L_ns)
    d_end = min(a.self_fit_end_ns if a.self_fit_end_ns is not None else s_end, L_ns)
    fits = {k: fit(t, z, a.fit_start_ns, s_end) for k, z in (("pp", Zcc), ("mm", Zaa), ("pm", Zca))}
    fits["Dc"], fits["Da"] = fit(t, self_c, a.fit_start_ns, d_end), fit(t, self_a, a.fit_start_ns, d_end)
    Dc, Da = fits["Dc"][0] / 6, fits["Da"][0] / 6
    raw = dict(scc=fits["pp"][0], saa=fits["mm"][0], sca=fits["pm"][0], Dc=Dc, Da=Da, V=V, Nc=Nc, Na=Na, qc=q_c, qa=q_a)

    drift = np.linalg.norm(com - com[0], axis=1)
    der = derived(**raw); yh = {k: der.pop(k) for k in YH_KEYS if k in der}
    res = dict(n_frames=n, dt_ps=dt_ps, length_ns=L_ns, q_cation=q_c, q_anion=q_a, V_nm3=V * 1e27, **der,
               com_drift_max_A=float(drift.max()), fit_ns=f"{a.fit_start_ns}-{s_end:g}", self_fit_ns=f"{a.fit_start_ns}-{d_end:g}")
    res["frame"] = a.frame                          # after the original columns, so existing CSV columns keep their positions
    res.update(yh)                                  # --yh-eta columns last
    curves = dict(t=t, Zpp=Zcc, Zmm=Zaa, Zpm=Zca, self_c=self_c, self_a=self_a)
    return res, raw, curves, fits, (s_end, d_end)


# ---------------------------------------------------------------- plots
def style(ax, title, xlabel, ylabel):
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    ax.set_xlabel(xlabel, color=INK2, fontsize=9); ax.set_ylabel(ylabel, color=INK2, fontsize=9)
    ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#bdbdbd")
    ax.tick_params(colors=INK2, labelsize=8)


def shade(ax, t0, t1):
    ax.axvspan(t0, t1, color="#f0f0f0", zorder=0, lw=0)


def plot_run(tag, res, curves, fits, windows):
    t, (s_end, d_end) = curves["t"], windows
    tn = t / 1e3; xmax = min(t[-1] / 1e3, max(1.5 * s_end, 1.5 * d_end))
    show = tn <= xmax
    pre_mS = E**2 / (6 * KB * a.T * res["V_nm3"] * 1e-27) * 1e-8 * 10          # (A^2/ps of sum qqZ) -> mS/cm
    qc, qa = res["q_cation"], res["q_anion"]
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5), constrained_layout=True)

    ax = axs[0, 0]; shade(ax, a.fit_start_ns, s_end)
    for key, lab, c in (("Zpp", "cation-cation  Z++", C_CAT), ("Zmm", "anion-anion  Z--", C_AN), ("Zpm", "cation-anion  Z+-", C_X)):
        _, k, b = fits[key[1:]]
        ax.plot(tn[show], curves[key][show] / 1e3, color=c, lw=1.5, label=lab)
        ax.plot(tn[show], (k * t[show] + b) / 1e3, color=c, lw=1, ls="--")
    ax.legend(frameon=False, fontsize=8); style(ax, "Collective displacements (dashed: fit)", "lag (ns)", "Z (10³ Å²)")

    ax = axs[0, 1]; shade(ax, a.fit_start_ns, s_end)
    qz = qc * qc * curves["Zpp"] + qa * qa * curves["Zmm"] + 2 * qc * qa * curves["Zpm"]
    ax.plot(tn[show], pre_mS * running_slope(t, qz, a.smooth_ps)[show], color=C_CAT, lw=1.5, label="running σ")
    ax.axhline(res["sigma_mS_cm"], color=INK, lw=1, ls="--", label=f"fitted σ = {res['sigma_mS_cm']:.2f}")
    ax.axhline(res["sigma_NE_mS_cm"], color=INK2, lw=1, ls=":", label=f"Nernst–Einstein σ = {res['sigma_NE_mS_cm']:.2f}")
    ax.legend(frameon=False, fontsize=8)
    style(ax, "Running conductivity (should flatten inside the shaded fit window)", "lag (ns)", "σ (mS/cm)")

    ax = axs[1, 0]; shade(ax, a.fit_start_ns, d_end)
    for key, fk, lab, c in (("self_c", "Dc", "cation", C_CAT), ("self_a", "Da", "anion", C_AN)):
        _, k, b = fits[fk]
        ax.plot(tn[show], curves[key][show], color=c, lw=1.5, label=lab)
        ax.plot(tn[show], k * t[show] + b, color=c, lw=1, ls="--")
    ax.legend(frameon=False, fontsize=8); style(ax, "Self MSD (dashed: fit)", "lag (ns)", "MSD (Å²)")

    ax = axs[1, 1]; shade(ax, a.fit_start_ns, d_end)
    for key, dk, lab, c in (("self_c", "D_cation", "cation", C_CAT), ("self_a", "D_anion", "anion", C_AN)):
        ax.plot(tn[show], running_slope(t, curves[key], a.smooth_ps)[show] / 6 * 1e-8 * 1e10, color=c, lw=1.5, label=lab)
        ax.axhline(res[dk] * 1e10, color=c, lw=1, ls="--")
    ax.legend(frameon=False, fontsize=8)
    style(ax, "Running self-diffusion coefficient (dashed: fitted D)", "lag (ns)", "D (10⁻¹⁰ m²/s)")

    fig.suptitle(f"{tag}   σ {res['sigma_mS_cm']:.2f} mS/cm · ionicity {res['ionicity']:.3f} · "
                 f"t+ {res['t_plus_onsager']:.3f} · ρ+ {res['rho_plus']:.3f}", x=0.01, ha="left", fontsize=11, color=INK)
    fig.savefig(f"{a.out}/diag_{tag}.png", dpi=130); plt.close(fig)


def plot_summary(tags, rows, pooled):
    qs = [("sigma_mS_cm", "σ (mS/cm)"), ("ionicity", "ionicity"), ("t_plus_onsager", "t+ (Onsager)"), ("rho_plus", "ρ+ (current fraction)")]
    fig, axs = plt.subplots(1, 4, figsize=(14, 3.6), constrained_layout=True)
    x = np.arange(len(tags))
    for ax, (k, lab) in zip(axs, qs):
        v = np.array([r[k] for r in rows]); mu, se = pooled[k]
        if np.isfinite(se): ax.axhspan(mu - se, mu + se, color="#e8f1fc", lw=0)
        ax.axhline(mu, color=C_CAT, lw=1, ls="--")
        ax.plot(x, v, "o", ms=8, color=C_CAT, mec="white", mew=2)
        ax.set_xticks(x, tags, rotation=35, ha="right", fontsize=7)
        style(ax, lab, "", "")
    fig.suptitle("Per-run values  (dashed: pooled estimate, band: ± standard error)", x=0.01, ha="left", fontsize=11, color=INK)
    fig.savefig(f"{a.out}/summary.png", dpi=130); plt.close(fig)


# ---------------------------------------------------------------- main
def make_tags(paths):
    tags = [os.path.relpath(os.path.dirname(os.path.abspath(p))).replace(os.sep, "_").strip("._") or "run" for p in paths]
    return [f"{tg}_{i}" if tags.count(tg) > 1 else tg for i, tg in enumerate(tags)]


print(f"Reference frame: {a.frame}" + ("  (solvent-fixed: COM of all non-ion atoms)" if a.frame == "solvent" else "  (whole-system COM)"))
tags = make_tags(a.dumps); rows, raws = [], []
for i, (d, tag) in enumerate(zip(a.dumps, tags)):
    data = a.data[0] if len(a.data) == 1 else a.data[i]
    print(f"--- {tag}: {d}  (data {data})", flush=True)
    r, raw, curves, fits, windows = run_one(d, data); rows.append(r); raws.append(raw)
    print(f"    {r['n_frames']} frames x {r['dt_ps']:g} ps = {r['length_ns']:.1f} ns | q+ {r['q_cation']:+.3f} q- {r['q_anion']:+.3f}"
          f" | sigma {r['sigma_mS_cm']:.2f} mS/cm | ionicity {r['ionicity']:.3f} | t+ {r['t_plus_onsager']:.3f}"
          f" | rho+ {r['rho_plus']:.3f} | COM drift max {r['com_drift_max_A']:.2g} A"
          + (f"\n    Yeh-Hummer (eta {a.yh_eta:g} Pa s, +{r['yh_shift'] * 1e10:.3f}e-10 m2/s): ionicity {r['ionicity_yh']:.3f}"
             f" | t+ (D) {r['t_plus_D_yh']:.3f}" if a.yh_eta is not None else ""))
    with open(f"{a.out}/curves_{tag}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["lag_ps", "Z_pp", "Z_mm", "Z_pm", "msd_self_cation", "msd_self_anion"])
        for row in zip(*(curves[k] for k in ("t", "Zpp", "Zmm", "Zpm", "self_c", "self_a"))):
            w.writerow([f"{v:.6g}" for v in row])
    if not a.no_plots: plot_run(tag, r, curves, fits, windows)

with open(f"{a.out}/onsager_runs.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["run", "dump"] + list(rows[0].keys()))
    for tag, d, r in zip(tags, a.dumps, rows): w.writerow([tag, d] + list(r.values()))

# pooled estimate: everything recomputed from run-averaged slopes; jackknife (leave one run out) for its error
n = len(rows)
def pool(idx): return derived(**{k: np.mean([raws[i][k] for i in idx]) for k in raws[0]})
full = pool(range(n))
if n > 1:
    jk = [pool([j for j in range(n) if j != i]) for i in range(n)]
    pooled = {k: (full[k], np.sqrt((n - 1) / n * sum((x[k] - np.mean([y[k] for y in jk]))**2 for x in jk))) for k in full}
else: pooled = {k: (full[k], np.nan) for k in full}

show = ["D_cation", "D_anion", "sigma_mS_cm", "sigma_full_charge_mS_cm", "sigma_NE_mS_cm", "ionicity",
        "t_plus_onsager", "rho_plus", "t_plus_D", "L_pp", "L_mm", "L_pm", "L_pp_distinct", "L_mm_distinct"]
if a.yh_eta is not None: show += YH_KEYS
print(f"\n=== {n} run(s) ===")
print(f"{'quantity':26s} {'mean of runs':>13s} {'+- se':>9s}   {'pooled':>11s} {'+- jackknife se':>15s}")
with open(f"{a.out}/onsager_summary.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["quantity", "mean_of_runs", "se", "sd", "pooled", "pooled_jackknife_se", "n"])
    for k in show + ["com_drift_max_A"]:
        v = np.array([r[k] for r in rows]); sd = v.std(ddof=1) if n > 1 else np.nan; se = sd / np.sqrt(n)
        p, pse = pooled.get(k, (np.nan, np.nan))
        w.writerow([k, v.mean(), se, sd, p, pse, n])
        print(f"{k:26s} {v.mean():13.4e} {se:9.2e}   {p:11.4e} {pse:15.2e}")
if not a.no_plots: plot_summary(tags, rows, pooled)
print(f"\nFit windows: collective {rows[0]['fit_ns']} ns, self-diffusion {rows[0]['self_fit_ns']} ns.")
print("Quote the 'pooled' column for ionicity, t+ and rho+ (ratio of averaged slopes, not average of noisy ratios).")
print("L_ij = slope/(6 kB T V) in SI units, summed over ions (not per mole).")
print("sigma uses the charges in --data; sigma_full_charge uses +-1 with the same dynamics.")
print(f"Yeh-Hummer: " + (f"_yh rows use eta {a.yh_eta:g} Pa s (self-D based quantities only; sigma, t+ Onsager, rho+ uncorrected)."
                         if a.yh_eta is not None else "not applied (--yh-eta not given)."))
print(f"Outputs in {a.out}/: onsager_runs.csv, onsager_summary.csv, curves_*.csv" + ("" if a.no_plots else ", diag_*.png, summary.png"))