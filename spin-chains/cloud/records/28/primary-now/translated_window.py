"""Exact short-time spectral filter for every translated time window."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import numpy as np

def energy_moments(p,degree):
    # K^j applied to the product vector changes only the first j sites.
    # A scalar moment is split at its midpoint. One additional site covers odd order.
    n=degree//2+2
    labels=np.arange(1<<n)
    swaps=[labels ^ ((((labels>>j)^(labels>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    pop=[i.bit_count() for i in range(1<<n)]
    weights=np.array([p.numerator**i*(p.denominator-p.numerator)**(n-i) for i in pop],dtype=object)
    diag=2*(labels&1)
    state=np.ones(len(labels),dtype=object)
    moments=[F(1)]
    for j in range(1,(degree+1)//2+1):
        next_state=diag*state
        for swap in swaps:
            next_state+=state-state[swap]
        for deg,norm in [(2*j-1,weights@(state*next_state)),(2*j,weights@(next_state*next_state))]:
            if deg<=degree:
                moments.append(F(norm,2**deg*p.denominator**n))
        state=next_state
    return moments

def filter_interval(m,s,order):
    center=sum((-1)**(j+1)*(2*s)**(2*j)*(m[2*j+1]-m[2*j])/(2*factorial(2*j)) for j in range(1,order+1))
    k=2*order+2
    err=(2*s)**k*(m[k+1]+m[k])/(2*factorial(k))
    return center-err,center+err

if __name__=='__main__':
    for p in (F(1,2),F(1,4)):
        m=energy_moments(p,25)
        for s in [F(1,4),F(1,2),F(3,4),F(1),F(5,4),F(3,2),F(7,4),F(2)]:
            lo,hi=filter_interval(m,s,11)
            print(str(p),str(s),float(lo),float(hi),flush=True)
