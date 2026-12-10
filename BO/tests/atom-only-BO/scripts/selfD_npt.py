import sys, json, numpy as np
sys.path.insert(0,'/home/michael/md-project/analysis-scripts')
from md_common import load_trajectory, compute_msd, fit_D, window_indices
from analyse import yeh_hummer_shift
d,out=sys.argv[1:3]
u,cat,an=load_trajectory(f'{d}/dump.lammpstrj',f'{d}/data.eq.lmp','type 10','type 8',start_step=500000,dt_ps=2.0)
L=float(np.mean([ts.dimensions[0] for ts in u.trajectory])); rng=np.random.default_rng(0)
o={'L':L,'frames':len(u.trajectory),'YH':yeh_hummer_shift(298.15,0.00488,L*1e-10)}
for lab,g in [('Li',cat),('PF6',an),('EC',u.select_atoms('type 7')),('DMC',u.select_atoms('type 4'))]:
    res=g.residues.n_residues; assert lab in('Li','PF6') or True
    t,m,pp=compute_msd(g,2.0); n0,n1=window_indices(t,1.0,0.4)
    # bootstrap over molecules (EC C2C / DMC C4C have 2 atoms per molecule)
    rid=g.resindices; ur=np.unique(rid); sl=np.polyfit(t[n0:n1],pp[n0:n1],1)[0]/6*1e-8
    ms=np.array([sl[rid==r].mean() for r in ur])
    bs=np.array([rng.choice(ms,len(ms)).mean() for _ in range(2000)])
    lo,hi=np.log(t[n0:n1]),np.log(m[n0:n1])
    o[lab]={'D':float(fit_D(t,m,1.0,0.4)),'boot':float(bs.std()),'n':len(ur),'loglog':float(np.polyfit(lo,hi,1)[0]),'D05':float(fit_D(t,m,0.5,0.4))}
o['win']=[float(t[n0]/1e3),float(t[n1-1]/1e3)]
json.dump(o,open(out,'w'))
