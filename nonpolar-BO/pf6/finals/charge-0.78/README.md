(.venv) michael@PGR9X3D50T:~/md-project/nonpolar-BO/pf6/bo$ python ~/md-project/nonpolar-BO/scripts/gp_fix.py --salt pf6 --evals evals_pf6.csv --config bo_config.json --fix q_scale=0.78
GP: 1.05**2 * Matern(length_scale=[0.642, 0.057, 0.126, 0.867, 0.645], nu=2.5) + WhiteKernel(noise_level=0.00676)
fixed: q_scale=0.78
param                      best   bounds
q_scale                   0.780   [0.6, 1.1]  (fixed)
sigma_li_oec              2.150   [2.133, 2.884]
sigma_li_odmc             2.133   [2.133, 2.884]  <- at bound
sigma_li_fp               2.190   [2.19, 2.961]  <- at bound
sigma_an_solv_scale       0.952   [0.85, 1.0]
predicted theta (rounded point): 0.110  [0.000, 0.746]  (mean, +-2 sd)
best observed: r9_m3_s2 theta=0.018

render flags:
  --q-scale 0.780 --sigma-li-oec 2.150 --sigma-li-odmc 2.133 --sigma-li-fp 2.190 --sigma-an-solv-scale 0.952


Hence, just use final but adjust charge scale to better reflect dynamics -- this is a quick exploration of whether satisfying both structure & dynamics is possible.