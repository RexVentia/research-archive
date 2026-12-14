"""Numerical first/last passage check for r=1 and ell=3.

The complete time range is capped by an analytic Bessel bound. Within that
range two independently spaced meshes bracket sign changes. Each cell around
the first and last passages is inspected for a grazing extremum as well.
These times are numerical checks of the analytic passage theorem.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from figures import three_retention
ROOT=Path(__file__).resolve().parents[1]


def probability(t):
    # Use the small-argument series limit at theta=0, where x_3=1.
    if np.ndim(t)==0:
        return 1. if t==0 else float(three_retention(float(t)))
    out=np.ones(len(t),float)
    mask=t>0
    out[mask]=three_retention(t[mask])
    return out


def endpoints(y,step):
    # For integer n, |J_n(z)|<=1. For theta>=10, x_3<=3.6*(5+4^2)/theta^4.
    stop=max(10., (76/y)**.25)
    first=None
    last=None
    prev_t,prev_g=0.,1.-y
    for start in range(1,int(np.ceil(stop/step))+1,25000):
        ts=np.arange(start,min(start+25000,int(np.ceil(stop/step))+1),dtype=float)*step
        g=probability(ts)-y
        nodes=np.r_[prev_t,ts]
        vals=np.r_[prev_g,g]
        for idx in np.flatnonzero(np.signbit(vals[:-1])!=np.signbit(vals[1:])):
            if first is None:
                first=brentq(lambda t:probability(t)-y,nodes[idx],nodes[idx+1],xtol=1e-12)
            last=(nodes[idx],nodes[idx+1])
        prev_t,prev_g=ts[-1],g[-1]
    last=brentq(lambda t:probability(t)-y,*last,xtol=1e-12)
    # Seek a first dip or a late return just beyond the detected outermost roots.
    for root,sign in ((first,1),(last,-1)):
        a,b=(root-2*np.pi,root-step) if sign==1 else (root+step,root+2*np.pi)
        edges=np.linspace(max(1e-5,a),b,33)
        for l,h in zip(edges[:-1],edges[1:]):
            opt=minimize_scalar(lambda t:sign*(probability(t)-y),bounds=(l,h),method='bounded')
            assert opt.fun>=0
    return first,last


def main():
    thresholds=list(csv.DictReader((ROOT/'baseline/results/thresholds.csv').open()))
    rows=[]
    for entry in thresholds:
        e,y=float(entry['eps']),float(entry['xstar'])
        if e not in (.01,.007,.005):
            continue
        one=endpoints(y,1/64)
        two=endpoints(y,1/128)
        assert max(abs(a-b) for a,b in zip(one,two))<1e-7
        f,l=two
        rows.append([e,y,f,l,l/f,f/(72/(5*np.pi)/y)**.2,l/(36/np.pi/y)**.2])
    with (ROOT/'data/passage_check.csv').open('w',newline='') as h:
        w=csv.writer(h);w.writerow(['epsilon','threshold','first_Jt','last_Jt','last_over_first','first_over_asymptote','last_over_asymptote']);w.writerows(rows)
    for r in rows:
        print(r)


if __name__=='__main__':
    main()
