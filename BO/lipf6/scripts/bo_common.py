"""
bo_common.py -- shared pieces of the final LiPF6 BO: config, parameter list, observables, scoring.
Every script imports this, so theta is always computed one way, from RAW observables, with the CURRENT config.

Scoring (rev4 form, see bo_config.json "_note"):
  tol    : t = ((x - value) / value / tol_rel)^2           tol_rel is one number, or per stage {"pass1","pass2"}
  window : t = ((x - lit) / w_lit)^2 + (max(0, lo - x, x - hi) / w_box)^2
theta = sum of the terms that have a value. A point's observed theta uses, for each observable, the value from the
highest stage that measured it, scored with that stage's tolerance. Predictions (suggest.py) use the pass-2 tolerance.

Observables (keys in result.json and evals.csv) and the target each one is scored against:
  density, f_ec, cn_solvent_total, ion_pairing, D_li, D_pf6, D_ec, D_dmc   -> same-named target
  r_li_o (f_EC-weighted mean of the EC and DMC carbonyl peaks), r_li_f    -> same-named window target
  ionicity, rho_plus -> final_stage targets (stage 3 only); conductivity is report-only
"""
import json, math, os, hashlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CONFIG = os.path.normpath(os.path.join(HERE, "..", "bo_config.json"))
SALT = "pf6"

STAGE_OBS = {   # which observables each stage measures
    1: ["density", "f_ec", "cn_solvent_total", "ion_pairing", "D_li", "D_pf6", "D_ec", "D_dmc",
        "r_li_o", "r_li_f"],
    2: ["f_ec", "cn_solvent_total", "ion_pairing", "D_li", "D_pf6", "D_ec", "D_dmc",
        "r_li_o", "r_li_f"],
    3: ["ionicity", "rho_plus"],
}
TARGET_OF = {}
FINAL = ("ionicity", "rho_plus")
STRUCTURE = ("density", "f_ec", "cn_solvent_total", "ion_pairing", "r_li_o", "r_li_f")  # promotion test
TRANSFORM = {"D_li": "log", "D_pf6": "log", "D_ec": "log", "D_dmc": "log",
             "f_ec": "logit", "ion_pairing": "logit", "ionicity": "logit", "rho_plus": "logit"}
REPORT_KEYS = ["cn_ec", "cn_dmc", "r_li_o_ec", "r_li_o_dmc", "r_li_o_ec_peak", "r_li_o_dmc_peak", "r_li_f_peak", "cip", "agg", "r_li_p", "D_li_raw", "D_pf6_raw", "D_ec_raw", "D_dmc_raw",
               "yh_shift", "box_L_A", "t_plus_onsager", "t_plus_D", "sigma_NE_yh",
               "conductivity_full", "conductivity_scaled", "ionicity_rawD",
               "eta_gk_mPas", "eta_gk_se", "eta_gk_tcut_ps", "eta_gk_nblocks", "eta_gk_flag",
               "ionicity_yh_eta_model", "yh_shift_eta_model"]
ALL_OBS = STAGE_OBS[1] + list(FINAL)


def load(config=DEFAULT_CONFIG):
    c = json.load(open(config))
    return c, c[SALT]


def param_names(P):
    """Free parameters in a fixed order: the per-atom set, then any ACTIVE escalation multiplier."""
    names = list(P["params"])
    names += [k for k, v in P["escalation"].items() if not k.startswith("_") and v.get("active")]
    return names


def param_box(P):
    names = param_names(P); spec = {**P["params"], **{k: v for k, v in P["escalation"].items() if not k.startswith("_")}}
    lo = np.array([spec[k]["lo"] for k in names], float); hi = np.array([spec[k]["hi"] for k in names], float)
    ilo = np.array([spec[k].get("init_lo", spec[k]["lo"]) for k in names], float)
    ihi = np.array([spec[k].get("init_hi", spec[k]["hi"]) for k in names], float)
    return names, lo, hi, ilo, ihi


def spec_of(P, obs):
    name = TARGET_OF.get(obs, obs)
    return P["final_stage"][name] if obs in FINAL else P["targets"][name]


def tol_for(spec, stage):
    t = spec["tol_rel"]
    if isinstance(t, dict):
        return t["pass2"] if stage is None or stage >= 2 else t["pass1"]
    return t


def term(spec, x, stage=None):
    """Penalty of one observable value x (numpy-friendly)."""
    if spec["type"] == "tol":
        return ((x - spec["value"]) / spec["value"] / tol_for(spec, stage)) ** 2
    box = np.maximum(0.0, np.maximum(spec["lo"] - x, x - spec["hi"]))
    return ((x - spec["lit"]) / spec["w_lit"]) ** 2 + (box / spec["w_box"]) ** 2


def noise_sd(P, obs, stage):
    """Simulation noise of one observable at one stage, as an SD in the observable's own units (or relative for
    'tol' targets, as stored). Used as per-point GP noise, after transforming."""
    s = spec_of(P, obs)
    n = s.get("sim_noise_rel", s.get("sim_noise"))
    if isinstance(n, dict):
        n = n["pass2"] if stage >= 2 else n["pass1"]
    return float(n)


def to_gp(obs, x):
    tr = TRANSFORM.get(obs)
    if tr == "log": return np.log(x)
    if tr == "logit":
        x = np.clip(x, 1e-4, 1 - 1e-4); return np.log(x / (1 - x))
    return np.asarray(x, float)


def from_gp(obs, z):
    tr = TRANSFORM.get(obs)
    if tr == "log": return np.exp(z)
    if tr == "logit": return 1 / (1 + np.exp(-z))
    return z


def gp_noise(P, obs, stage, x):
    """Noise SD in GP (transformed) space for a value x measured at `stage`."""
    s = spec_of(P, obs); n = noise_sd(P, obs, stage)
    rel = "sim_noise_rel" in s
    tr = TRANSFORM.get(obs)
    if tr == "log": return n if rel else n / max(x, 1e-12)
    if tr == "logit":
        a = n * abs(x) if rel else n; xx = min(max(x, 1e-3), 1 - 1e-3); return a / (xx * (1 - xx))
    return n * abs(x) if rel else n


def best_values(rows):
    """{obs: (value, stage)} using, for each observable, the highest stage that measured it."""
    out = {}
    for r in sorted(rows, key=lambda r: int(r["stage"])):
        st = int(r["stage"])
        for k in ALL_OBS:
            v = r.get(k, "")
            if v not in ("", None) and not (isinstance(v, float) and math.isnan(v)):
                out[k] = (float(v), st)
    return out


def score_point(P, best, include_final=True):
    """Observed terms and theta of one point from best_values(). Missing observables are skipped (and listed)."""
    terms, missing = {}, []
    for k in ALL_OBS:
        if k in FINAL and not include_final:
            continue
        if k in best:
            v, st = best[k]; terms[k] = float(term(spec_of(P, k), v, st))
        elif k not in FINAL:
            missing.append(k)
    return terms, sum(terms.values()), missing


def passes(terms):
    """Proposed pass rule (bo_config acquisition.pass_rule): every scored term <= 1."""
    return bool(terms) and all(t <= 1.0 for t in terms.values())


def objective_hash(P):
    blob = json.dumps({"targets": P["targets"], "final_stage": P["final_stage"]}, sort_keys=True)
    return hashlib.sha1(blob.encode()).hexdigest()[:10]
