import sys, json, numpy as np
sys.path.insert(0, '/home/michael/md-project/analysis-scripts')
from md_common import load_trajectory, compute_msd, fit_D, window_indices
from analyse import yeh_hummer_shift
d = sys.argv[1]
u, cat, an = load_trajectory(f'{d}/dump.lammpstrj', f'{d}/data.eq.lmp', 'type 10', 'type 8', start_step=500000, dt_ps=2.0)
ec, dmc = u.select_atoms('type 7'), u.select_atoms('type 4')
L = np.mean([ts.dimensions[0] for ts in u.trajectory])
out = {'L_A': L, 'n_li': len(cat)}
for lab, g in [('Li', cat), ('PF6', an), ('EC', ec), ('DMC', dmc)]:
    t, m, _ = compute_msd(g, 2.0)
    out[lab] = fit_D(t, m, 1.0, 0.4)
n0, n1 = window_indices(t, 1.0, 0.4); out['window_ns'] = (t[n0]/1e3, t[n1-1]/1e3)
ref = json.load(open('/home/michael/md-project/analysis-scripts/reference_data.json'))['pf6']
out['YH'] = yeh_hummer_shift(ref.get('target_T_K', 298.15), ref['viscosity_Pas'], L*1e-10)
out['ref'] = {k: ref.get(k) for k in ['D_cation_m2s','D_anion_m2s','D_ec_m2s','D_dmc_m2s','viscosity_Pas']}
print(json.dumps(out, default=float))
