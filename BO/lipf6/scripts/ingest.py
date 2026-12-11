#!/usr/bin/env python3
"""
ingest.py -- append ONE analysed stage of ONE point (result_stage<N>.json) to evals.csv. Append-only.

    python scripts/ingest.py r2_p3/result_stage1.json --round 2
    python scripts/ingest.py r2_p3/NVT/result_stage2.json --round 2
    python scripts/ingest.py r2_p3/NVT/result_stage3.json --round 2

evals.csv has one row per (point, stage): parameters, every raw observable that stage measured (blank otherwise),
report-only quantities and QC. Nothing scored is stored: theta is always recomputed from the raw columns with the
current bo_config (status.py, suggest.py), so changing a target never needs a re-ingest.
Refused unless --accept "reason": first-trough cutoff fell back to 3.0 A, |density drift| > analysis.max_density_drift_pct,
missing/NaN observables, a duplicate result, the same point+stage twice, or parameters that differ from the point's
earlier stages (a promoted run must use the same params.inc).
"""
import argparse, csv, json, os, sys, hashlib, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bo_common import load, DEFAULT_CONFIG, ALL_OBS, REPORT_KEYS, objective_hash

_C, _P = load(DEFAULT_CONFIG)     # columns: every parameter and every escalation multiplier in the config (active or not)
PARAM_COLS = list(_P["params"]) + [k for k in _P["escalation"] if not k.startswith("_")] + ["sigma_li", "eps_li"]
COLS = (["eval_id", "point", "round", "stage", "seed", "machine", "when"] + PARAM_COLS + ALL_OBS + REPORT_KEYS
        + ["cut_ec", "cut_dmc", "cut_anion", "fallback", "density_drift_pct", "objective_hash", "accepted_reason", "warnings", "result_sha"])

ap = argparse.ArgumentParser()
ap.add_argument("result"); ap.add_argument("--round", type=int, required=True)
ap.add_argument("--config", default=DEFAULT_CONFIG)
ap.add_argument("--evals", default=os.path.join(os.path.dirname(DEFAULT_CONFIG), "evals.csv"))
ap.add_argument("--accept", default="")
a = ap.parse_args()
C, P = load(a.config)

raw = open(a.result, "rb").read(); sha = hashlib.sha1(raw).hexdigest()[:12]; r = json.loads(raw)
o, rep, qc, prm, st = r["observables"], r["report"], r["qc"], r["params"], int(r["stage"])
rows = list(csv.DictReader(open(a.evals))) if os.path.exists(a.evals) else []
if rows and list(rows[0].keys()) != COLS: sys.exit(f"{a.evals} has a different column layout")
problems = []
if any(row["result_sha"] == sha for row in rows): sys.exit("duplicate: this result file is already ingested")
if any(row["point"] == r["label"] and int(row["stage"]) == st for row in rows): problems.append(f"{r['label']} stage {st} already in evals")
fb = [k for k, v in qc.get("fallback", {}).items() if v]
if fb: problems.append(f"cutoff fallback ({', '.join(fb)})")
if abs(qc.get("density_drift_pct", 0.0)) > P["analysis"]["max_density_drift_pct"]: problems.append(f"density drift {qc['density_drift_pct']:+.3f}%")
bad = [k for k, v in o.items() if v is None or (isinstance(v, float) and math.isnan(v))] + qc.get("missing", [])
if bad: problems.append(f"missing/NaN observables: {sorted(set(bad))}")
prev = [row for row in rows if row["point"] == r["label"]]
for row in prev:
    for k in PARAM_COLS:
        if row[k] not in ("", None) and k in prm and abs(float(row[k]) - float(prm[k])) > 1e-6:
            problems.append(f"param {k} {prm[k]} differs from {r['label']} stage {row['stage']} ({row[k]})"); break
if prev and int(prev[0]["round"]) != a.round: print(f"note: {r['label']} first ingested in round {prev[0]['round']}; keeping --round {a.round} as given")
if problems and not a.accept:
    print("REFUSED:\n  - " + "\n  - ".join(problems) + "\nRe-run, or ingest anyway with --accept \"reason\"."); sys.exit(1)

cut = qc.get("cutoffs", {})
row = {"eval_id": len(rows) + 1, "point": r["label"], "round": a.round, "stage": st, "seed": r.get("seed"),
       "machine": r.get("machine"), "when": r.get("when"),
       **{k: prm.get(k, 1.0 if k.endswith("_mult") else "") for k in PARAM_COLS},
       **{k: o.get(k, "") for k in ALL_OBS}, **{k: rep.get(k, "") for k in REPORT_KEYS},
       "cut_ec": cut.get("EC", ""), "cut_dmc": cut.get("DMC", ""), "cut_anion": cut.get("ANION", ""), "fallback": ",".join(fb),
       "density_drift_pct": qc.get("density_drift_pct", ""), "objective_hash": objective_hash(P), "accepted_reason": a.accept,
       "warnings": "; ".join(qc.get("warnings", [])), "result_sha": sha}
new = not os.path.exists(a.evals)
with open(a.evals, "a", newline="") as f:
    w = csv.DictWriter(f, COLS)
    if new: w.writeheader()
    w.writerow(row)
print(f"eval {row['eval_id']}: {r['label']} stage {st} (round {a.round}) -> {a.evals}" + (f"  [accepted: {a.accept}]" if problems else ""))
