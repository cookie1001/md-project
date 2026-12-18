#!/usr/bin/env python3
"""
analyse_run.py -- analyse ONE pass-1 (NPT) or pass-2 (NVT) run and write result_stage<N>.json for ingest.py.

    cd r2_p3        && python ../scripts/analyse_run.py --stage 1 --label r2_p3 > analysis_stage1.txt
    cd r2_p3/NVT    && python ../../scripts/analyse_run.py --stage 2 --label r2_p3 > analysis_stage2.txt

Defaults per stage (override with the flags):
  stage 1: dump.lammpstrj, topology data.eq.lmp, params ./params.inc.json
  stage 2: dump.prod.lammpstrj, topology data.nvt_start.lmp, params ./params.inc.json, frames up to step 10,000,000
           (so a pass-3-extended dump is still analysed over its first 20 ns only)
Both skip the first 1 ns (analysis.start_step). Observables (all RAW; theta is computed later from these):
  density (stage 1 only)            mean over analysed frames (+ first/second-half drift, QC)
  cn_ec, cn_dmc -> f_ec, cn_solvent_total   floating first-trough cutoffs (solvation_analysis), contact atoms
  ion_pairing = 1 - SSIP            fraction of Li-frames with >= 1 anion in the first shell (also cip, agg reported)
  D_li, D_pf6, D_ec, D_dmc          MSD slope (fit: stage 1 1 ns to 0.4 x run, stage 2 1-3 ns), Yeh-Hummer corrected with the box L, in 1e-10 m2/s; raw kept
  r_li_o, r_li_f                    Gaussian centre of the first-shell n(r) (contacts.py gauss_A, as the neutron fits);
                                    r_li_o = f_EC x Li-O(EC) + (1-f_EC) x Li-O(DMC); g(r) peaks, widths and r_li_p reported
"""
import argparse, json, os, sys, socket, datetime, warnings
import numpy as np
import MDAnalysis as mda
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bo_common import load, DEFAULT_CONFIG, STAGE_OBS
from md_common import compute_msd, fit_D
from contacts import contact_distances
from gk import eta_gk
from solvation_analysis import Solute

KB = 1.380649e-23
ap = argparse.ArgumentParser()
ap.add_argument("--stage", type=int, choices=(1, 2), required=True)
ap.add_argument("--config", default=DEFAULT_CONFIG)
ap.add_argument("--dump"); ap.add_argument("--data"); ap.add_argument("--params-json", default="params.inc.json")
ap.add_argument("--start-step", type=int); ap.add_argument("--stop-step", type=int)
ap.add_argument("--label", required=True); ap.add_argument("--seed", type=int)
ap.add_argument("--timestep-fs", type=float, default=2.0)
ap.add_argument("--out")
a = ap.parse_args()
C, P = load(a.config); A = P["analysis"]; S = P["types"]["sel"]
dump = a.dump or ("dump.lammpstrj" if a.stage == 1 else "dump.prod.lammpstrj")
data = a.data or ("data.eq.lmp" if a.stage == 1 else "data.nvt_start.lmp")
start = A["start_step"] if a.start_step is None else a.start_step
stop = (None if a.stage == 1 else A["stop_step_stage2"]) if a.stop_step is None else a.stop_step
out = a.out or f"result_stage{a.stage}.json"
for f in (dump, data, a.params_json):
    if not os.path.exists(f): sys.exit(f"missing {f} (run inside the point folder, or pass --dump/--data/--params-json)")

u = mda.Universe(data, dump, topology_format="DATA", format="LAMMPSDUMP")
steps = [ts.data["step"] for ts in u.trajectory[:2]]; dstep = steps[1] - steps[0]; step0 = steps[0]
f0 = max(0, -(-(start - step0) // dstep)); f1 = len(u.trajectory) if stop is None else min(len(u.trajectory), (stop - step0) // dstep + 1)
dt_ps = dstep * a.timestep_fs / 1000
u.transfer_to_memory(start=f0, stop=f1)
n = len(u.trajectory); run_ns = (n - 1) * dt_ps / 1000
print(f"=== {a.label} | stage {a.stage} | {dump}: frames {f0}-{f1 - 1} ({n} x {dt_ps:g} ps = {run_ns:.2f} ns analysed) ===")

li, P_at = u.select_atoms(S["cation"]), u.select_atoms(S["anion"])
ec_m, dmc_m = u.select_atoms(S["ec"]), u.select_atoms(S["dmc"])
ec_o = u.select_atoms(f"(byres ({S['ec']})) and ({S['o']})"); dmc_o = u.select_atoms(f"(byres ({S['dmc']})) and ({S['o']})")
an_f = u.select_atoms(f"(byres ({S['anion']})) and ({S['anion_coord']})")
for nm, g in (("Li", li), ("P", P_at), ("EC", ec_m), ("DMC", dmc_m), ("EC O", ec_o), ("DMC O", dmc_o), ("F", an_f)):
    if len(g) == 0: sys.exit(f"selection for {nm} matched nothing")

obs, rep, qc = {}, {}, {}
# ---- density (stage 1; the NVT box is fixed)
mass = u.atoms.masses.sum() * 1.66053906660e-24
vols = np.array([np.prod(ts.dimensions[:3]) for ts in u.trajectory]); rho = mass / (vols * 1e-24)
L_A = float(np.mean(vols) ** (1 / 3)); rep["box_L_A"] = L_A
if a.stage == 1:
    h = n // 2; obs["density"] = float(rho.mean()); qc["density_drift_pct"] = float(100 * (rho[h:].mean() - rho[:h].mean()) / rho.mean())

# ---- shell: CNs, f_EC, pairing (solvation_analysis, floating cutoffs)
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    sol = Solute.from_atoms(li, {"EC": ec_o, "DMC": dmc_o, "ANION": an_f}, solute_name="Li",
                            analysis_classes=["coordination", "speciation"],
                            kernel_kwargs={"default": 3.0, "failure_behavior": "warn", "cutoff_region": (1.5, A["cutoff_max_A"])},
                            rdf_init_kwargs={"norm": "rdf", "range": (0.0, 10.0), "nbins": A["rdf_nbins"]})
    sol.run()
qc["warnings"] = sorted({str(w.message) for w in wl})
cn = {k: float(sol.coordination.coordination_numbers.get(k, 0.0)) for k in ("EC", "DMC", "ANION")}
cut = {k: float(sol.radii[k]) for k in cn}; qc["cutoffs"] = cut; qc["fallback"] = {k: abs(cut[k] - 3.0) < 1e-9 for k in cut}
sp = sol.speciation.speciation_fraction.copy()        # one row per shell composition, column "fraction" (as shell_analysis.py)
if "ANION" not in sp.columns: sp["ANION"] = 0
na = sp["ANION"].astype(int); fr = sp["fraction"]
ssip = float(fr[na == 0].sum()); tot = float(fr.sum())
rep.update(cn_ec=cn["EC"], cn_dmc=cn["DMC"], cn_anion=cn["ANION"], cip=float(fr[na == 1].sum()),
           agg=float(fr[na >= 2].sum()), speciation_coverage=tot)
obs["f_ec"] = cn["EC"] / (cn["EC"] + cn["DMC"]); obs["cn_solvent_total"] = cn["EC"] + cn["DMC"]
obs["ion_pairing"] = 1.0 - ssip / tot if tot > 0 else float("nan")

# ---- contacts
ct = contact_distances(u, li, {"O(EC)": ec_o, "O(DMC)": dmc_o, "F": an_f, "P": P_at},
                       cutoffs={"O(EC)": cut["EC"], "O(DMC)": cut["DMC"], "F": cut["ANION"], "P": 4.5})
# scored: Gaussian centre of the first-shell distance distribution (what Kameda/Maeda's neutron fits report); g(r) peaks reported
rep["r_li_o_ec"], rep["r_li_o_dmc"], obs["r_li_f"] = ct["O(EC)"]["gauss_A"], ct["O(DMC)"]["gauss_A"], ct["F"]["gauss_A"]
obs["r_li_o"] = obs["f_ec"] * rep["r_li_o_ec"] + (1 - obs["f_ec"]) * rep["r_li_o_dmc"]   # mean over the shell's carbonyl O (as the lit blend)
rep["r_li_o_ec_peak"], rep["r_li_o_dmc_peak"], rep["r_li_f_peak"] = ct["O(EC)"]["peak_A"], ct["O(DMC)"]["peak_A"], ct["F"]["peak_A"]
rep["r_li_p"] = ct["P"]["peak_A"]; rep["contacts"] = ct

# ---- self-diffusion (+ Yeh-Hummer)
yh = A["yeh_hummer"]; shift = KB * yh["T_K"] * yh["xi"] / (6 * np.pi * yh["eta_Pas"] * L_A * 1e-10)
rep["yh_shift"] = shift * 1e10                     # all D stored in 1e-10 m2/s, the unit of the targets
end_frac = A["msd_fit_end_frac"] if a.stage == 1 else A["msd_fit_end_ns_stage2"] / run_ns   # stage 2: fixed 1-3 ns (see bo_config analysis note)
for key, g in (("D_li", li), ("D_pf6", P_at), ("D_ec", ec_m), ("D_dmc", dmc_m)):
    t, m, _ = compute_msd(g, dt_ps)
    d = float(fit_D(t, m, A["msd_fit_start_ns"], end_frac)); rep[key + "_raw"] = d * 1e10; obs[key] = (d + shift) * 1e10
rep["msd_fit_ns"] = [A["msd_fit_start_ns"], round(end_frac * run_ns, 3)]

# ---- Green-Kubo viscosity: only if a visc_gk_stage2.txt exists (pass 2 no longer records it; pass 3 does, see analyse_onsager.py)
if a.stage == 2 and os.path.exists("visc_gk_stage2.txt"):
    rep.update(eta_gk(["visc_gk_stage2.txt"], L_A ** 3, A["yeh_hummer"]["T_K"], plot="visc_gk_stage2.png"))

missing = [k for k in STAGE_OBS[a.stage] if k not in obs or not np.isfinite(obs[k])]
if missing: qc["missing"] = missing
params = json.load(open(a.params_json))
res = {"label": a.label, "stage": a.stage, "seed": a.seed, "machine": socket.gethostname(),
       "when": datetime.datetime.now().isoformat(timespec="seconds"), "dump": os.path.abspath(dump), "data": os.path.abspath(data),
       "frames": [int(f0), int(f1 - 1)], "dt_ps": dt_ps, "analysed_ns": run_ns,
       "params": params, "observables": obs, "report": rep, "qc": qc}
json.dump(res, open(out, "w"), indent=1)

print("params: " + "  ".join(f"{k} {params[k]:.4g}" for k in params.get("active_params", []) if k in params))
for k, v in obs.items(): print(f"  {k:18s} {v:.5g}")
print(f"  report: CN EC {cn['EC']:.3f}  DMC {cn['DMC']:.3f}  anion {cn['ANION']:.3f} | SSIP {ssip:.3f} CIP {rep['cip']:.3f} AGG {rep['agg']:.3f}"
      f" | Li-P {rep['r_li_p']:.3f} A | YH shift {shift*1e10:.3f}e-10 (L {L_A:.2f} A) | MSD fit {rep['msd_fit_ns']} ns")
print(f"  cutoffs EC {cut['EC']:.2f} DMC {cut['DMC']:.2f} anion {cut['ANION']:.2f}"
      + ("  ** FALLBACK: " + ",".join(k for k, v in qc["fallback"].items() if v) if any(qc["fallback"].values()) else ""))
if "eta_gk_nblocks" in rep:
    print(f"  GK viscosity (recorded): {rep.get('eta_gk_mPas', float('nan')):.2f} +- {rep.get('eta_gk_se', float('nan')):.2f} mPa s"
          f" ({rep['eta_gk_nblocks']} blocks, t_cut {rep.get('eta_gk_tcut_ps', float('nan')):.0f} ps; expt 4.88)"
          + (f"  ** {rep['eta_gk_flag']}" if rep.get("eta_gk_flag") else "") + "  -> visc_gk_stage2.png")
if "density_drift_pct" in qc: print(f"  density drift 1st->2nd half {qc['density_drift_pct']:+.3f}%")
if qc["warnings"]: print("  WARNINGS: " + "; ".join(qc["warnings"]))
if missing: print("  MISSING: " + ", ".join(missing))
print(f"wrote {out}")
