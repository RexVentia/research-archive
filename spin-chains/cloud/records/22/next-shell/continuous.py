"""Exact temporal interpolation of the two-copy witness; compare derivative orders."""
from fractions import Fraction as F
from math import comb,factorial,prod
from functools import lru_cache
from pathlib import Path
import csv,sys
import verify as v
sys.path.insert(0,str(v.HERE.parent/'new-round/entropy'))
from energy_moments import ceilroot,apply

@lru_cache(None)
def derivative_bound(p,order):
    n=order
    weights=[p**i.bit_count()*(1-p)**(n-i.bit_count()) for i in range(2**n)]
    powers=[[F(1)]*2**n]
    for k in range(n):
        x=powers[-1]
        powers.append([z-p*y for y,z in zip(x,apply(x))])
    mu=[sum(w*a*b for w,a,b in zip(weights,powers[k//2],powers[k-k//2])) for k in range(2*n+1)]
    nu=[sum(comb(k,j)*mu[j]*mu[k-j] for j in range(k+1)) for k in range(2*n+1)]
    return sum(F(comb(n,k),2)*ceilroot(nu[2*k]*nu[2*n-2*k]) for k in range(n+1))
def constants():
    for n in (2,4,6,8):
        d=sum(derivative_bound(p,n) for p in (F(1,2),F(1,4)))
        print(n,float(d),float(d/factorial(n)*prod(F(2*j+1,4)**2 for j in range(n//2))),flush=True)
if __name__=='__main__': constants()
