# Run once, 17 Dec 2026. args: name dump timestep_fs nvt_start_step -> z_<name>.npz (Li, anion centre, EC C2C, DMC C4C) every 10 ps. Set S to the output folder.
import sys, numpy as np, pandas as pd
name,f,dt_fs,start=sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]); S='/tmp/claude-1000/-home-michael-md-project/68d85029-dff9-41c6-9980-02c9baf7a511/scratchpad/'
want={'D_li':'Li','D_an':None,'D_ec':'C2C','D_dmc':'C4C'}; out={k:[] for k in want}; steps=[]; last=-1; ids=None; every=round(10000/dt_fs)
with open(f,'rb') as h:
    while True:
        l=h.readline()
        if not l: break
        assert l.startswith(b'ITEM: TIMESTEP'),l
        st=int(h.readline()); h.readline(); N=int(h.readline()); h.readline(); box=[h.readline().split() for _ in range(3)]; h.readline()
        lines=[h.readline() for _ in range(N)]
        if not lines[-1].endswith(b'\n'): break
        if st<start or st<=last or (st-start)%every: continue
        last=st
        if ids is None:
            el={}; 
            for q in lines: w=q.split(None,4); el.setdefault(w[3].decode(),set()).add(int(w[0]))
            an=next(e for e in ('P','NBT','SBT') if e in el); want['D_an']=an; ids={k:el[e] for k,e in want.items()}; m={i:k for k,s in ids.items() for i in s}
            L=float(box[0][1])-float(box[0][0])
        fr={k:[] for k in want}
        for q in lines:
            w=q.split(None,1); k=m.get(int(w[0]))
            if k: v=w[1].split(); fr[k].append((int(w[0]),float(v[4]),float(v[5]),float(v[6])))
        for k in fr: a=np.array(sorted(fr[k])); out[k].append(a[:,1:].astype('f4'))
        steps.append(st)
s=np.array(steps); assert (np.diff(s)==every).all(),np.unique(np.diff(s))
np.savez(S+f'z_{name}.npz',L=L,dt=.01,**{k:np.array(v) for k,v in out.items()}); print(name,'ns',(len(s)-1)*.01,'anion',want['D_an'],{k:v[0].shape[0] for k,v in out.items()},'L',round(L,2),flush=True)
