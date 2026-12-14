"""Classical tilt profiles and comparisons against both saved quantum trajectories."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'第七轮'/'分布'))
from common import D,tags,read,h,C,save
def frame(c):
    # P'=sQ+cZ, Q'=-sP, Z'=-cP.
    def fun(s,a):
        P,Q,Z=a.reshape(3,3)
        return np.r_[s*Q+c*Z,-s*P,-c*P]
    S=40. if c<1 else 14.
    sol=solve_ivp(fun,(0,S),np.eye(3).flatten(),rtol=3e-12,atol=1e-13,method='DOP853',dense_output=True)
    assert sol.success
    P,Q,Z=sol.y[:,-1].reshape(3,3);w=np.hypot(S,c)
    v=(S*Z-c*Q)/w-c/w**3*P
    b=max(S,c/np.sqrt(5))
    err=12*c*b/(b*b+c*c)**3
    m=np.exp(-np.pi*c*c/4)
    assert abs(v[2]-m)<err+5e-9 and abs(np.linalg.norm(v)-1)<err+5e-9
    X=np.r_[v[:2],0.];X/=np.linalg.norm(X)
    basis=np.stack((X,np.cross([0,0,1],X),[0,0,1]))
    def value(s):
        s=np.asarray(s)
        r=sol.sol(s)[6:].T@basis.T
        assert np.max(np.abs(np.sum(r*r,axis=1)-1))<2e-9
        w=np.hypot(s,c)
        assert np.all(np.abs(np.sqrt(1-m*m)*r[:,0]+m*r[:,2]-s/w)<=c/w**3+5*err+1e-8)
        return r
    return value,err
s,w=np.polynomial.legendre.leggauss(384);s=1.95+.1*s;w/=2
rows=[]
for c in [2*np.sqrt(np.log(2)/np.pi),1.5,2.,3.,4.,6.,8.,12.,16.,24.,32.,50.,80.,120.]:
    value,err=frame(c)
    if not rows:reference=value
    r=value(s);m=np.exp(-np.pi*c*c/4)
    z=r[:,2];x=r[:,0]
    rows.append([c,-np.pi*c*c/4,w@x**2,w@z**2,w@np.abs(z),w@h(z),c*c*(w@x**2),err])
    print(' '.join('%.6f'%u for u in rows[-1][:7]),flush=True)
save(here/'tilts.csv','c log_m XX ZZ absZ coherence scaled_XX end_vector_tail_bound',rows)
data=[]
for rank,tag in tags.items():
    for p in [1,2]:
        traj={(int(r['t']),int(r['d'])):np.array([float(r[k]) for k in ['X','Y','Z','XX','ZZ']]) for r in read(D/(tag+f'_p{p}.csv'))}
        for t in sorted({t for t,d in traj if t>=100}):
            ds=np.arange(int(np.floor(2.8*np.sqrt(t)+.5)));s=(ds+.5)/np.sqrt(t)
            b=np.array([traj[t,d] for d in ds])
            keep=(s>=1.85)&(s<=2.05)
            r=b[keep]
            errs=[]
            if p==1:
                target=reference(s)
                err=np.sqrt(((target-b[:,:3])**2).mean(0))
                errs=list(err)+[np.sqrt(np.mean((target[:,0]**2-b[:,3])**2))]
            else:errs=['']*4
            data.append([rank,p,t,keep.sum(),r[:,3].mean(),r[:,4].mean(),abs(r[:,2]).mean(),C(r[:,:3]).mean(),*errs])
            if t in (100,400,750):print([round(float(x),5) for x in data[-1] if x!=''])
save(here/'matched.csv','rank p t n XX ZZ absZ coherence rmsX rmsY rmsZ rmsXX',data)
