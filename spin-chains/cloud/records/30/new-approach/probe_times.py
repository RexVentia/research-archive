"""Rigorous Taylor enclosures from exact half-line energy moments."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys
import csv
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'primary-now'))
from translated_window import energy_moments

def interval(m,t):
    n=26
    mid=sum((-1)**(k//2)*t**k*(2*m[k+1]-m[k])/factorial(k) for k in range(0,n,2))
    err=t**n*(2*m[n+1]+m[n])/factorial(n)
    return mid-err,mid+err

def decimal(x,upper):
    scale=10**9
    i=-((-x*scale).__floor__()) if upper else (x*scale).__floor__()
    return f'{i/scale:.9f}'
if __name__=='__main__':
    A,B=[energy_moments(p,27) for p in (Q(1,2),Q(1,4))]
    with (here/'probe_times.csv').open('w') as fp:
        w=csv.writer(fp)
        w.writerow(['theta','fA_minus_fB_lower','fA_minus_fB_upper'])
        for k in range(25):
            t=Q(k,8);al,ah=interval(A,t);bl,bh=interval(B,t)
            w.writerow([str(t),decimal(al-bh,False),decimal(ah-bl,True)])
