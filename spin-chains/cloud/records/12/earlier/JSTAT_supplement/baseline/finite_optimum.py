"""Earliest possible threshold in a fixed block with an M-site preparation budget."""
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import jv
from scipy.fft import dst

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'


def propagation(t,ell,m):
    j=np.arange(1,ell+1)[:,None]
    n=np.arange(1,m+1)[None,:]
    orders=np.arange(1-m,ell+m+1)
    bessel=jv(orders,2*t)
    return (1j)**(j-n)*bessel[j-n+m-1]-(1j)**(j+n)*bessel[j+n+m-1]


def optimum(ell,m,threshold):
    @lru_cache(maxsize=8192)
    def gap(t):
        U=propagation(t,ell,m)
        return float(np.linalg.eigvalsh(U.conj().T@U)[0]-threshold)

    prev=0.
    for t in np.arange(.125,4*ell+.125,.125):
        if gap(t)<0:
            root=brentq(gap,prev,t,xtol=3.e-12)
            break
        prev=t
    else:
        raise ValueError('No sign change detected.')
    # Uniform second-derivative bound for the occupation in each fixed state.
    # It still bounds interpolation from below after taking a minimum over states.
    before=root-1.e-6
    stack=[(0.,before)]
    checks=0
    while stack:
        a,b=stack.pop()
        if min(gap(a),gap(b))>(b-a)**2/2:
            checks+=1
            continue
        if min(gap(a),gap(b))<=0 or b-a<1.e-9:
            raise ArithmeticError('earliest-root exclusion failed')
        c=(a+b)/2
        stack.extend([(a,c),(c,b)])
    U=propagation(root,ell,m)
    vals,vec=np.linalg.eigh(U.conj().T@U)
    q=vec[:,0]
    q*=np.exp(-1j*np.angle(q[np.argmax(abs(q))]))
    def fixed(t):
        v=propagation(t,ell,m)@q
        return np.vdot(v,v).real-threshold
    pre,post=fixed(root-1.e-6),fixed(root+1.e-6)
    assert pre>0>post and abs(vals[0]-threshold)<1.e-11
    # Independent sine-basis propagation on an open chain with a distant right wall.
    n=1024
    modes=np.pi*np.arange(1,n+1)/(n+1)
    launch=np.zeros(n,complex);launch[:m]=q
    wave=dst(np.exp(2j*root*np.cos(modes))*dst(launch,type=1,norm='ortho'),type=1,norm='ortho')
    err=abs(np.vdot(wave[:ell],wave[:ell]).real-threshold)
    assert err<1.e-11
    return root,q,checks,(post-pre)/(2.e-6),err


def main():
    x=float(pd.read_csv(OUT/'thresholds.csv').query('eps==0.0325').xstar.iloc[0])
    stats=[]; states=[]
    for ell in [32,128]:
        for m in range(1,6):
            t,q,n,deriv,err=optimum(ell,m,x)
            stats.append((ell,m,x,t,n,deriv,err))
            states.extend((ell,m,j,c.real,c.imag) for j,c in enumerate(q,1))
    pd.DataFrame(stats,columns=['ell','support','xstar','first_optimal_Jt','certified_intervals','slope','dst_error']).to_csv(OUT/'finite_optimum.csv',index=False)
    pd.DataFrame(states,columns=['ell','support','site','real','imag']).to_csv(OUT/'finite_optimal_states.csv',index=False)
    print(pd.DataFrame(stats).to_string(index=False,header=False))


if __name__=='__main__':
    main()
