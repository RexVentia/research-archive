"""Exploratory only. Optimize a fixed witness from time-averaged outcome probabilities."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import entr
D=Path(__file__).resolve().parent

def one(rank,h):
    raw=np.loadtxt(D.parent/'混合度'/f'window_{rank}.csv',delimiter=',',skiprows=1)
    assert np.array_equal(raw[:,0],np.arange(180,212.25,.25))
    k=h*np.sinc(h*(raw[:,0]-196)/np.pi)**8/(151*np.pi/315)/4
    m=k.sum()
    assert 0<m<1
    b=k@raw[:,6]/m
    P=(k@raw[:,8:]/m).reshape(14,2)
    assert P.min()>0 and abs(P.sum()-1)<1e-11
    H=entr(P).sum()-entr(P.sum(axis=1)).sum()
    best=np.log(2)-entr([(1+b)/2,(1-b)/2]).sum()-H
    out=[]
    for cap in [.4,.55,.7,.85,1.,1.3,2.]:
        f=np.round(np.clip(.5*np.log(P[:,0]/P[:,1]),-cap,cap),3)
        beta=round(float(np.arctanh(b)),3)
        assert 0<beta<2.5
        cost=np.log(2*np.cosh(f[:,None]))-f[:,None]*np.array([1,-1])
        inside=beta*b-np.log(np.cosh(beta))-(P*cost).sum()
        assert inside<=best+1e-11
        worst=-beta-np.log(np.cosh(beta))-np.log(2*np.cosh(cap))-cap
        adjusted=m*inside+(1-m)*worst-1e-7
        equal=adjusted/(2*m*(cap+beta))
        out.append(dict(rank=rank,h=h,cap=cap,beta=beta,mass=m,b=b,conditional_entropy=H,optimum_seen=best,
                        chosen_seen=inside,adjusted=adjusted,equal_error_target=equal,
                        logits=' '.join(f'{v:.3f}' for v in f)))
    return out

if __name__=='__main__':
    out=[]
    for rank in (32,48):
        for h in (.15,.18,.20):
            rows=one(rank,h)
            print(max(rows,key=lambda r:r['equal_error_target']))
            out.extend(rows)
    with (D/'optimal.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
