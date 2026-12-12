#!/usr/bin/env python3
"""
analyse_onsager.py -- pass-3 analysis: runs analysis-scripts/onsager.py (unchanged, default barycentric frame) on the
point's 100 ns NVT dump and writes result_stage3.json for ingest.py.
Scored: ionicity = sigma / sigma_NE with sigma_NE from Yeh-Hummer-corrected self-D (sigma itself is box-size independent),
and rho+. Reported: conductivity with integer and with scaled charges (no YH), Onsager t+, raw-D ionicity, Green-Kubo
viscosity (pass-3 blocks) and ionicity with YH from the model's own GK eta instead of the experimental one.

    cd r2_p3/NVT && python ../../scripts/analyse_onsager.py --label r2_p3 > analysis_stage3.txt

Uses data.nvt_start.lmp (it carries the scaled charges), skips the first 1 ns, fits 1-5 ns (as the x* replicates whose
spread sets the pass-3 noise in bo_config). Refuses a dump shorter than --min-ns (default 95 ns): pass 3 means 100 ns.
"""
import argparse, csv, json, os, subprocess, sys, socket, datetime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bo_common import load, DEFAULT_CONFIG
from gk import eta_gk

ONSAGER = os.path.expanduser("~/md-project/analysis-scripts/onsager.py")
ap = argparse.ArgumentParser()
ap.add_argument("--label", required=True); ap.add_argument("--config", default=DEFAULT_CONFIG)
ap.add_argument("--dump", default="dump.prod.lammpstrj"); ap.add_argument("--data", default="data.nvt_start.lmp")
ap.add_argument("--params-json", default="params.inc.json")
ap.add_argument("--fit-start-ns", type=float, default=1.0); ap.add_argument("--fit-end-ns", type=float, default=5.0)
ap.add_argument("--min-ns", type=float, default=95.0); ap.add_argument("--out", default="result_stage3.json")
a = ap.parse_args()
C, P = load(a.config); S = P["types"]["sel"]

cmd = [sys.executable, ONSAGER, a.dump, "--data", a.data, "--cation-sel", S["cation"], "--anion-sel", S["anion"],
       "--start-step", str(P["analysis"]["start_step"]), "--timestep-fs", "2", "--fit-start-ns", str(a.fit_start_ns),
       "--fit-end-ns", str(a.fit_end_ns), "--T", str(P["analysis"]["yeh_hummer"]["T_K"]),
       "--yh-eta", str(P["analysis"]["yeh_hummer"]["eta_Pas"]), "--out", "onsager_stage3"]
print("$ " + " ".join(cmd), flush=True)
r = subprocess.run(cmd, capture_output=True, text=True)
print(r.stdout[-4000:])
if r.returncode: print(r.stderr[-3000:]); sys.exit("onsager.py failed")
row = next(csv.DictReader(open("onsager_stage3/onsager_runs.csv")))
L = float(row["length_ns"])
if L < a.min_ns: sys.exit(f"dump covers {L:.1f} ns analysed (< {a.min_ns}); pass 3 needs the 100 ns run")
f = lambda k: float(row[k])
obs = {"ionicity": f("ionicity_yh"), "rho_plus": f("rho_plus")}          # ionicity: sigma_NE from YH-corrected D (onsager.py --yh-eta)
rep = {"conductivity_full": f("sigma_full_charge_mS_cm"), "conductivity_scaled": f("sigma_mS_cm"), "sigma_NE_yh": f("sigma_NE_yh_mS_cm"),
       "ionicity_rawD": f("ionicity"), "yh_shift": f("yh_shift") * 1e10, "box_L_A": f("V_nm3") ** (1 / 3) * 10,
       "t_plus_onsager": f("t_plus_onsager"), "t_plus_D": f("t_plus_D_yh"),
       "D_li_onsager_raw": f("D_cation") * 1e10, "D_pf6_onsager_raw": f("D_anion") * 1e10,
       "frame": row.get("frame", "barycentric"), "fit_ns": row["fit_ns"], "analysed_ns": L}
gkf = [f for f in ("visc_gk_stage2.txt", "visc_gk_stage3.txt") if os.path.exists(f)]   # pass 3 only now; a pass-2 file (older runs) is pooled if present
if gkf: rep.update(eta_gk(gkf, f("V_nm3") * 1e3, P["analysis"]["yeh_hummer"]["T_K"], plot="visc_gk_stage3.png"))   # recorded, not scored
eta_m = rep.get("eta_gk_mPas", float("nan")) * 1e-3                    # model eta, Pa s
if eta_m > 0:   # YH with the model's own eta: shift scales as 1/eta. sigma_NE ~ Dc + Da needs Nc qc^2 = Na qa^2 (1:1 salt, equal |q|).
    sh_e, Dc, Da = f("yh_shift"), f("D_cation"), f("D_anion")
    sh_m = sh_e * P["analysis"]["yeh_hummer"]["eta_Pas"] / eta_m
    rep["yh_shift_eta_model"] = sh_m * 1e10
    rep["ionicity_yh_eta_model"] = f("ionicity_yh") * (Dc + Da + 2 * sh_e) / (Dc + Da + 2 * sh_m)
res = {"label": a.label, "stage": 3, "seed": None, "machine": socket.gethostname(),
       "when": datetime.datetime.now().isoformat(timespec="seconds"), "dump": os.path.abspath(a.dump),
       "params": json.load(open(a.params_json)), "observables": obs, "report": rep, "qc": {"warnings": [], "fallback": {}}}
json.dump(res, open(a.out, "w"), indent=1)
print("  " + "  ".join(f"{k} {v:.4g}" for k, v in obs.items()) + f"  (ionicity raw D {rep['ionicity_rawD']:.3f})"
      + f"\n  report: sigma integer charge {rep['conductivity_full']:.3f}, scaled {rep['conductivity_scaled']:.3f} mS/cm | t+ (Onsager) {rep['t_plus_onsager']:.3f}  ({L:.1f} ns)")
if "eta_gk_nblocks" in rep:
    print(f"  GK viscosity (recorded): {rep.get('eta_gk_mPas', float('nan')):.2f} +- {rep.get('eta_gk_se', float('nan')):.2f} mPa s"
          f" ({rep['eta_gk_nblocks']} blocks, t_cut {rep.get('eta_gk_tcut_ps', float('nan')):.0f} ps; expt 4.88)"
          + (f"  ** {rep['eta_gk_flag']}" if rep.get("eta_gk_flag") else "") + "  -> visc_gk_stage3.png")
if "ionicity_yh_eta_model" in rep:
    print(f"  ionicity: YH with expt eta {obs['ionicity']:.3f} (scored) | YH with model eta {rep['ionicity_yh_eta_model']:.3f}"
          f" (shift {rep['yh_shift_eta_model']:.3f} vs {rep['yh_shift']:.3f} e-10) | raw D {rep['ionicity_rawD']:.3f}")
print(f"wrote {a.out}")
