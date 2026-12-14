from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.special import entr
import xxx_bulk_certificate as c
w=Path(__file__).resolve().parent
cutoff=40
items=c.configurations(cutoff+1,True)
observations=[]
for p in (F(1,2), F(1,4)):
    ins,_,_,_=c.graph(items,p,cutoff,True)
    xs=[x for x,k in items if k<=cutoff]
    ix={x:i for i,x in enumerate(xs)}
    w0=float(4*p*(1-p))
    scale=np.array([w0**(.5*x.bit_count()) for x in xs])
    u=np.zeros(len(xs));u[0]=1.
    links=[]
    for d in range(9,17):
        b=c.bit(d)
        js=np.array([i for i,x in enumerate(xs) if x&b]); ks=np.array([ix[xs[j]^b] for j in js])
        links.append((js,ks))
    outcomes=[]
    for step in range(5):
        data=expm_multiply(-1j*ins/8,u,start=0.,stop=6.,num=25)
        for a in data[(1 if step else 0):]:
            psi=scale*a
            row=[]
            for js,ks in links:
                q=np.vdot(psi[js],psi[js]).real
                co=np.vdot(psi[ks],psi[js])
                z=float(p)+(1-2*float(p))*q+np.sqrt(w0)*co.real
                leng=((1-2*q)**2+4*abs(co)**2)**.5
                t=np.clip((1-leng)/2,0,1)
                row.append(entr(z)+entr(1-z)-entr(t)-entr(1-t))
            outcomes.append(row)
        u=data[-1]
    observations.append(np.array(outcomes))
g=observations[0]-observations[1]
for i in range(8):
    v=g[:,i]
    idx=np.flatnonzero(v<-.002)
    if len(idx): print(i+9,'first',idx[0]/4,v[idx[0]],'lowest',np.nanargmin(v)/4,np.nanmin(v),'first local',[(j/4,round(v[j],5)) for j in idx if 0<j<len(v)-1 and v[j]<=min(v[j-1],v[j+1])][:2],flush=True)
    else:print(i+9,'none',np.nanmin(v))
np.save(w/'scan.npy',g)
