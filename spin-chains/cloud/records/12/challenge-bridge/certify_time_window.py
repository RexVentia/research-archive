"""Certify a continuous triangular window, using exact time-derivative energy moments."""
from fractions import Fraction as F
from math import comb,isqrt
from pathlib import Path
import csv
here=Path(__file__).resolve().parent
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
if __name__=='__main__':
    bound=sum(derivative_bound(p) for p in (F(1,2),F(1,4)))
    L=F(1,4)
    error=7*L**4*bound/720
    print("fourth derivative <=",float(bound),"uniform quadrature error <=",float(error))
    for d in [4,6]:
        name=f'certified_contrast_d{d}.csv'
        with (here/name).open() as f: rows=list(csv.DictReader(f))[:3]
        limits=[sum(k*F(row[key])/12 for k,row in zip((1,10,1),rows)) for key in ('B_minus_A_u_lower','B_minus_A_u_upper')]
        lo,hi=limits[0]-error,limits[1]+error
        assert lo>F(11,200)
        print(f"Continuous triangular mean d={d}: [{float(lo):.10f},{float(hi):.10f}], strictly greater than 11/200")
