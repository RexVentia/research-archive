"""Conditional-environment visibility and a held-out, parameter-free-in-time phase-noise test."""
import csv
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import entr
from scipy.optimize import brentq
root=Path(__file__).resolve().parents[2]
dest=Path(__file__).resolve().parent
data=root/'horizon-front'
def entropy(q):
    return entr(q)+entr(1.-q)
def F(v):
    return entropy((1-np.sqrt(np.clip(1-4*v,0,1)))/2)
def state(df):
    v=df.occupation*(1-df.occupation)
    ml=df.small_eigenvalue
    det=ml*(1-ml)
    V=1.-det/v
    assert V.min()>-1e-8 and V.max()<1.00000001 and (v>0).all()
    V=np.clip(V,0.,1.)
    assert np.max(np.abs(F(v)-F(v*(1-V))-df.asymmetry))<1e-8
    return v,V
rows=[]
for pa in sorted(data.glob('*_p50.csv.gz')):
    mode=pa.name.split('_p50')[0]
    a,b=[pd.read_csv(pa.with_name(mode+f'_p{p}.csv.gz')).set_index(['theta','d']).sort_index() for p in [50,25]]
    va,Va=state(a); vb,Vb=state(b)
    tab=pd.concat([va.rename('va'),vb.rename('vb'),Va.rename('Va'),Vb.rename('Vb'),a.asymmetry.rename('Ca'),b.asymmetry.rename('Cb')],axis=1).dropna()
    for t,sub in tab.groupby(level=0):
        if t<50:continue
        sub=sub.droplevel(0)
        for c in (1.2,1.5,1.75,2.,2.25,2.5,3.,3.9):
            d=int(np.floor(c*np.sqrt(t)))
            if d not in sub.index:continue
            s=sub.loc[d]
            J=float(F(s.va)-F(s.vb)); G=s.Ca-s.Cb
            if min(s.Va,s.Vb)<=0 or max(s.Va,s.Vb)>=1:continue
            ratio=np.log(s.Va)/np.log(s.Vb)
            rows.append((mode,t,c,d,s.va,s.vb,s.Va,s.Vb,J,G,ratio))
columns='mode t c d va vb Va2 Vb2 J G noise_ratio'.split()
ray=pd.DataFrame(rows,columns=columns)
ray.to_csv(dest/'quantum_rays.csv.gz',index=False,compression='gzip')
print('Archive coverage by mode')
print(ray.groupby('mode').t.max().to_string())
print('quantum preparation contrast')
for c in [1.2,2,2.5,3.9]:
    rr=ray[(ray.c==c)&(ray.t>=100)]
    print(c,'cases',len(rr),'positive J/negative G',len(rr[(rr.J>0)&(rr.G<0)]))
    print(rr[rr.t.isin([200,400,600,800,1000])].groupby('t')[['Va2','Vb2','noise_ratio','J','G']].agg(['min','max']).round(4).to_string())
print('Held-out time-dependent response at d=floor(2 sqrt(t))')
out=[]
for (mo,c),dd in ray.groupby(['mode','c']):
    tr=dd[(dd.t>=100)&(dd.t<=300)]; te=dd[(dd.t>=500)&(dd.t<=1000)]
    if len(tr)<5 or len(te)<5:continue
    # Scale of phase variance may depend on t and xi, fixed but unknown tilt multiplier k.
    k=np.dot(np.log(tr.Vb2),np.log(tr.Va2))/np.dot(np.log(tr.Vb2),np.log(tr.Vb2))
    delta=np.mean(tr.Vb2-tr.Va2)
    for name,pred in [('common_phase_noise',te.Vb2),('tilt_susceptibility_4_3',te.Vb2**(4/3)),
                      ('fitted_ratio',te.Vb2**k),('fitted_constant_visibility_difference',np.clip(te.Vb2-delta,0,1))]:
        predgap=F(te.va)-F(te.va*(1-pred))-F(te.vb)+F(te.vb*(1-te.Vb2))
        err=predgap-te.G
        out.append((mo,c,k,delta,name,len(te),te.t.min(),te.t.max(),np.sqrt(np.mean(err**2)),np.median(abs(err)),np.mean(np.sign(predgap)!=np.sign(te.G))))
fit=pd.DataFrame(out,columns='mode c fitted_log_ratio fitted_difference model n t_min t_max gap_rmse median_abs_error sign_disagree'.split())
fit.to_csv(dest/'holdout.csv',index=False)
print(fit[fit.c==2].groupby('model')[['gap_rmse','sign_disagree']].agg(['min','max']).to_string())
