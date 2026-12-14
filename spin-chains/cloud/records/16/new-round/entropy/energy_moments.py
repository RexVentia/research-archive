"""Certify a continuous triangular window, using exact time-derivative energy moments."""
from fractions import Fraction as F
from math import comb,isqrt
def ceilroot(q):
    return F(isqrt(q.numerator*10**12//q.denominator)+1,10**6)
def apply(x):
    n=len(x).bit_length()-1
    out=[v*int(bool(i&1)) for i,v in enumerate(x)]
    for i in range(len(x)):
        for j in range(n-1):
            if ((i>>j)^(i>>(j+1)))&1:
                k=i^(3<<j)
                out[i]+=(x[i]-x[k])/2
    return out
def derivative_bound(p,order=4):
    n=4
    weights=[p**i.bit_count()*(1-p)**(n-i.bit_count()) for i in range(2**n)]
    # Relative to a uniform sector vector K preserves total spin-z. Four applications
    # to the initial product reach at most site 3, so these eight moments are exact.
    v=[[F(1)]*2**n]
    for _ in range(4):
        v.append([a-p*b for a,b in zip(apply(v[-1]),v[-1])])
    mu=[sum(w*a*b for w,a,b in zip(weights,v[k//2],v[k-k//2])) for k in range(9)]
    nu=[sum(comb(k,j)*mu[j]*mu[k-j] for j in range(k+1)) for k in range(9)]
    return sum(F(comb(order,k),2)*ceilroot(nu[2*k]*nu[2*order-2*k]) for k in range(order+1))
