# Run once, 17 Dec 2026, for FINAL-stage2-window.txt. Reads npz files made by stage2_extract.py; set S to their folder.
import numpy as np, os
S='/tmp/claude-1000/-home-michael-md-project/68d85029-dff9-41c6-9980-02c9baf7a511/scratchpad/'
K=['D_li','D_an','D_ec','D_dmc']; DT=.01
def msd(x):
    x=x.astype('f8'); T=len(x); x=x-x.mean(0)
    f=np.fft.rfft(x,n=2*T,axis=0); s2=np.fft.irfft((np.abs(f)**2).sum(2),n=2*T,axis=0)[:T].mean(1)/(T-np.arange(T))
    D=(x**2).sum(2).mean(1); c=np.concatenate([[0],np.cumsum(D)]); m=np.arange(T)
    return (2*c[-1]-c[m]-(c[-1]-c[T-m]))/(T-m)-2*s2
def fit(m,a,b):
    i,j=round(a/DT),round(b/DT)+1; return np.polyfit(np.arange(i,j)*DT,m[i:j],1)[0]/6*.1   # A2/ns -> 1e-10 m2/s
SYS={'x*(5)':['x_NVT-seed2','x_NVT-seed3','x_both-seed10','x_both-seed11','x_both-seed12']}
for n in 'pf6_final pf6_q078 pf6_r2p8 pf6_q07 fsi_q07 otf_q07 otf_120 pol_pf6 pol_fsi pol_otf pf6_xs20'.split(): SYS[n]=['z_'+n]
SYS['otf_20(3)']=['z_otf_20a','z_otf_20b','z_otf_20c']
def load(n):
    z=np.load(S+n+'.npz'); 
    if n[0]=='x': return {k:z['D_pf6' if k=='D_an' else k][::2] for k in K}
    return {k:z[k] for k in K}
TE={4:[1.6],9:[1.6,2,3,3.6],19:[1.6,2,3,4,5,7.6],49:[3,5,10,19.6]}   # analysed length : window ends
R={}; AL={}; BI={}; MEAN={}
for s,fs in SYS.items():
    if not all(os.path.exists(S+f+'.npz') for f in fs): print('missing',s); continue
    for f in fs:
        d=load(f); n=len(d['D_li'])
        for k in K:
            x=d[k]; m=msd(x[100:]); MEAN.setdefault((s,k),[]).append(fit(m,1,3))
            l=np.log(m[1:]); t=np.log(np.arange(1,len(m))*DT); al=[np.polyfit(t[int(a/DT):int(b/DT)],l[int(a/DT):int(b/DT)],1)[0] for a,b in((.3,.7),(.7,1.5),(1,3),(3,8))]
            AL.setdefault((s,k),[]).append(al); BI.setdefault((s,k),[]).append(fit(m,1,3)/fit(m,3,10)-1)
            for T,E in TE.items():
                st=round((T+1)/DT); nb=(n-1)//st
                for b in range(nb):
                    mm=msd(x[b*st+100:(b+1)*st+1])
                    for e in E: R.setdefault((s,k,T,e),[]).append(fit(mm,1,e))
def pooled(ss,k,T,e):
    num=den=0
    for s in ss:
        v=np.array(R.get((s,k,T,e),[]))
        if len(v)>1: num+=((v-v.mean())**2).sum()/v.mean()**2; den+=len(v)-1
    return (100*np.sqrt(num/den) if den else np.nan,den)
print('mean raw D (fit 1-3 on whole run)'); [print(f'{s:10s}',' '.join(f"{k} {np.mean(MEAN[s,k]):5.2f}" for k in K)) for s in SYS if (s,'D_li') in MEAN]
print('\nalpha over lags .3-.7 / .7-1.5 / 1-3 / 3-8 ns'); [print(f'{s:10s}','  '.join(k[2:]+' '+'/'.join('%.2f'%a for a in np.mean(AL[s,k],0)) for k in K)) for s in SYS if (s,'D_li') in AL]
print('\nD(1-3)/D(3-10)-1 on whole run, %'); [print(f'{s:10s}',' '.join(f"{k} {100*np.mean(BI[s,k]):+5.1f}" for k in K)) for s in SYS if (s,'D_li') in BI]
print('mean over systems excl. x*:',{k:'%+.1f +- %.1f'%(100*np.mean(v:=[np.mean(BI[s,k]) for s in SYS if (s,k) in BI and s!='x*(5)']),100*np.std(v,ddof=1)/len(v)**.5) for k in K})
G={'x*':['x*(5)'],'other LiPF6 60-box':['pf6_final','pf6_q078','pf6_r2p8','pf6_q07'],'LiFSI+LiOTf 60/120':['fsi_q07','otf_q07','otf_120'],'20-box':['otf_20(3)','pf6_xs20'],'polarisable':['pol_pf6','pol_fsi','pol_otf'],'ALL but x*':[s for s in SYS if s!='x*(5)']}
for T,E in TE.items():
    print(f'\nSD of raw D, %, {T} ns analysed')
    for g,ss in G.items():
        print(f'{g:20s} dof {pooled(ss,"D_li",T,E[0])[1]:3d} |',' | '.join(k[2:]+' '+' '.join(f'{e:g}:{pooled(ss,k,T,e)[0]:.1f}' for e in E) for k in K))
