"""bo_objective.py -- the stage-1 structural objective, in one place (analyse_run, suggest and
any re-scoring all import this, so theta is always recomputed from RAW observables).

theta = (d_rho/tol_rho)^2 + (d_fEC/tol_f)^2 + P(CN_EC) + P(CN_DMC) + P(CN_anion)
  d_rho = (rho - rho_exp)/rho_exp ;  d_fEC = (f - f_exp)/f_exp   (relative errors)
  P(x)  = ((x - lit)/w_lit)^2  +  (max(0, lo - x, x - hi)/w_box)^2
          (weak pull to the literature value + soft window)
  CN_anion = contact anions per cation (rev2). Only included if the salt's objective has a
  "cn_anion" block; a block with null numbers is an error, not a silent zero.
Numbers live in bo_config.json[salt]["objective"]; never edit them mid-BO.
"""
import json, hashlib


def load_objective(config_path, salt):
    cfg = json.load(open(config_path))[salt]
    return cfg["objective"], cfg


def objective_hash(obj):
    return hashlib.sha1(json.dumps(obj, sort_keys=True).encode()).hexdigest()[:10]


def _P(x, c):
    box = max(0.0, c["lo"] - x, x - c["hi"])
    return ((x - c["lit"]) / c["w_lit"]) ** 2 + (box / c["w_box"]) ** 2


def score(density, cn_ec, cn_dmc, obj, cn_anion=None):
    """Returns dict of terms and total theta. f_EC = CN_EC/(CN_EC+CN_DMC).
    t_cn_anion is 0.0 when the objective has no cn_anion block."""
    f = cn_ec / (cn_ec + cn_dmc)
    d = obj["density"]; ff = obj["f_ec"]
    t_rho = (((density - d["target_gcm3"]) / d["target_gcm3"]) / d["tol_rel"]) ** 2
    t_f = (((f - ff["target"]) / ff["target"]) / ff["tol_rel"]) ** 2
    t_ec = _P(cn_ec, obj["cn_ec"]); t_dmc = _P(cn_dmc, obj["cn_dmc"])
    t_an = 0.0
    if "cn_anion" in obj:
        c = obj["cn_anion"]
        if any(c.get(k) is None for k in ("lit", "lo", "hi", "w_lit", "w_box")):
            raise ValueError("objective has a cn_anion block with null numbers -- fill it in bo_config.json first")
        if cn_anion is None:
            raise ValueError("objective has a cn_anion term but no cn_anion value was passed")
        t_an = _P(cn_anion, c)
    return {"f_ec": f, "t_density": t_rho, "t_fec": t_f, "t_cn_ec": t_ec, "t_cn_dmc": t_dmc,
            "t_cn_anion": t_an, "theta": t_rho + t_f + t_ec + t_dmc + t_an}
