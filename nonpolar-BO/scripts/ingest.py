#!/usr/bin/env python3
"""
ingest.py -- append ONE analysed run (result.json from analyse_run.py) to evals.csv.
Append-only; raw observables are stored (theta columns are for convenience: suggest.py and any
re-scoring recompute theta from the raw columns). Refuses a run with a problem unless you pass
--accept "reason" (the reason is stored):  any CN cutoff fell back to default (rev2: the anion CN is in theta,
so an anion fallback is refused too), |density drift| above --max-drift %, NaNs, params missing, or a duplicate.
A low-pairing run often has no Li-F trough at all; the 3.0 A fallback is then a reasonable contact cutoff, so
--accept "no Li-F trough (low pairing), 3.0 A fallback ok" is fine there -- but look at the CN first.
Refuses to append to an evals.csv with a different column layout (run the migration scripts once).

    python ingest.py result.json --round 1 [--accept "why"] [--evals evals.csv]
"""
import argparse, csv, json, os, sys, hashlib, math

COLS = ["eval_id", "round", "label", "machine", "when", "seed", "salt",
        "q_scale", "sigma_li_oec", "sigma_li_odmc", "sigma_li_fp", "sigma_an_solv_scale",
        "density", "density_drift_pct", "cn_ec", "cn_dmc", "cn_anion", "f_ec",
        "cut_ec", "cut_dmc", "cut_anion", "fallback_ec", "fallback_dmc", "fallback_anion",
        "theta", "t_density", "t_fec", "t_cn_ec", "t_cn_dmc", "t_cn_anion",
        "objective_hash", "n_frames", "start_step", "accepted_reason", "warnings", "result_sha"]

ap = argparse.ArgumentParser()
ap.add_argument("result"); ap.add_argument("--round", type=int, required=True)
ap.add_argument("--evals", default="evals.csv"); ap.add_argument("--accept", default="")
ap.add_argument("--max-drift", type=float, default=0.3, help="max |density drift| in %% (default 0.3)")
a = ap.parse_args()

raw = open(a.result, "rb").read(); sha = hashlib.sha1(raw).hexdigest()[:12]
r = json.loads(raw); o = r["observables"]; p = r["params"]; fb = r["cutoff_fallback"]
problems = []
if not p: problems.append("no params in result.json (analyse_run needs --params-json)")
if p and "sigma_li_fp" not in p: problems.append("params has no sigma_li_fp (re-render with the rev2 render_params.py)")
if p and "sigma_an_solv_scale" not in p: problems.append("params has no sigma_an_solv_scale (re-render with the rev3 render_params.py)")
if fb["EC"] or fb["DMC"] or fb["ANION"]:
    problems.append(f"cutoff fallback (EC {fb['EC']}, DMC {fb['DMC']}, ANION {fb['ANION']}; anion CN {o['cn_anion']:.3f})")
if r["warnings"] and not any(fb.values()):
    print("note: solvation_analysis warned (" + "; ".join(r["warnings"]) + ") but all cutoffs were found -- logged only.")
if abs(o["density_drift_pct"]) > a.max_drift: problems.append(f"density drift {o['density_drift_pct']:+.3f}% > {a.max_drift}%")
if any(isinstance(v, float) and math.isnan(v) for v in o.values()): problems.append("NaN observable")

rows = list(csv.DictReader(open(a.evals))) if os.path.exists(a.evals) else []
if os.path.exists(a.evals):
    hdr = next(csv.reader(open(a.evals)), None)
    if hdr is not None and hdr != COLS:
        sys.exit(f"{a.evals} has a different column layout. Run the matching migration script on it first (migrate_add_param.py for rev3).")
if any(x["result_sha"] == sha for x in rows): sys.exit(f"duplicate: this result.json is already in {a.evals}")
if problems and not a.accept:
    print("REFUSED:\n  - " + "\n  - ".join(problems) + "\nRe-run, or ingest anyway with --accept \"reason\"."); sys.exit(1)

t = r["theta_terms"]; c = r["cutoffs"]
row = {"eval_id": len(rows) + 1, "round": a.round, "label": r["label"], "machine": r["machine"], "when": r["when"],
       "seed": r["seed"], "salt": r["salt"], "q_scale": p["q_scale"], "sigma_li_oec": p["sigma_li_oec"],
       "sigma_li_odmc": p["sigma_li_odmc"], "sigma_li_fp": p.get("sigma_li_fp"),
       "sigma_an_solv_scale": p.get("sigma_an_solv_scale"), "density": o["density"], "density_drift_pct": o["density_drift_pct"],
       "cn_ec": o["cn_ec"], "cn_dmc": o["cn_dmc"], "cn_anion": o["cn_anion"], "f_ec": o["f_ec"],
       "cut_ec": c["EC"], "cut_dmc": c["DMC"], "cut_anion": c["ANION"],
       "fallback_ec": fb["EC"], "fallback_dmc": fb["DMC"], "fallback_anion": fb["ANION"],
       "theta": t["theta"], "t_density": t["t_density"], "t_fec": t["t_fec"], "t_cn_ec": t["t_cn_ec"], "t_cn_dmc": t["t_cn_dmc"],
       "t_cn_anion": t.get("t_cn_anion", ""), "objective_hash": r["objective_hash"], "n_frames": r["n_frames"], "start_step": r["start_step"],
       "accepted_reason": a.accept, "warnings": "; ".join(r["warnings"]), "result_sha": sha}
if rows and rows[0]["objective_hash"] != row["objective_hash"]:
    print("WARNING: objective in bo_config.json differs from earlier rows (objective_hash). theta columns are not comparable; "
          "suggest.py recomputes from raw observables with the CURRENT config.")
new = not os.path.exists(a.evals)
with open(a.evals, "a", newline="") as f:
    w = csv.DictWriter(f, COLS)
    if new: w.writeheader()
    w.writerow(row)
print(f"eval {row['eval_id']} (round {a.round}) appended to {a.evals}: theta {t['theta']:.3f}"
      + (f"  [accepted: {a.accept}]" if problems else ""))