"""Exact checks of the auxiliary sweep, overlaps, invisible vector and truncations."""
from fractions import Fraction as F
from itertools import product
from math import comb
from collections import defaultdict
from pathlib import Path
import csv

def K(n,m,p,u=F(1,2)):
    z=s=F(1)
    for j in range(1,min(n,m)+1):
        z*=F((n+1-j)*(m+1-j),j)*p/(1-p)/(2*u+n+m-j)
        s+=z
    return s

def local(n,u):
    # Uniform input conditional on count; propagate all swap histories in reverse circuit.
    for h in range(n+1):
        a={b+(0,):F(1,comb(n,h)) for b in product(range(2),repeat=n) if sum(b)==h}
        for j in reversed(range(n)):
            out=defaultdict(F)
            for b,w in a.items():
                c=list(b);c[j],c[-1]=c[-1],c[j]
                out[b]+=w*(u+j)/(u+j+1)
                out[tuple(c)]+=w/(u+j+1)
            a=out
        for b in product(range(2),repeat=n+1):
            if sum(b)!=h:continue
            assert a[b]==(h/(u+n) if b[-1] else 1-h/(u+n))/comb(n,h-b[-1])

def overlap(n,m,p,u):
    # Independent deposits remaining i,j. A simultaneous deposit multiplies by 1/q.
    d={(0,0):F(1)}
    for i in range(n+1):
        for j in range(m+1):
            if i+j==0:continue
            a=i/(u+n);b=j/(u+m)
            d[i,j]=(a*(1-b)*d.get((i-1,j),0)+(1-a)*b*d.get((i,j-1),0)
                   +a*b*d.get((i-1,j-1),0)/(1-p))/(a+b-a*b)
    return d[n,m]

def residual(n,p):
    # Squared distance to span(v1,...,vn).
    a=[[K(i,j,p) for j in range(n+1)] for i in range(n+1)]
    for i in range(n,0,-1):
        assert a[i][i]>0
        for j in range(i):
            z=a[j][i]/a[i][i]
            for k in range(i):a[j][k]-=z*a[i][k]
    return a[0][0]

if __name__=='__main__':
    for u in (F(1,2),F(7,4)):
        for n in range(1,8):local(n,u)
        for p in (F(1,2),F(1,4)):
            for n in range(1,9):
                for m in range(n+1):assert overlap(n,m,p,u)==K(n,m,p,u)
    for n in range(1,50):
        t=F(2,2*n+1)
        assert 1-F(3,2)*n*t+F(2,3)*n*(n-1)*t*t/(1+(1-2*t)/3)==0
    with Path(__file__).with_name('distance.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['p','n','P_mass','lower','upper_exact','upper'])
        for p in (F(1,2),F(1,4)):
            q=1-p;v=1+9*q/(4*p)+q*q/(2*p*p);c=1-q*q/3
            lower=p*p+(1-c)**2/(v-c*c/(p*p))
            last=1
            for n in (1,2,3,5,8,12,20,32):
                r=residual(n,p);assert p*p<lower<=r<last;last=r
                w.writerow([p,n,p*p,lower,r,float(r)])
            print(p,lower,float(lower),float(last))
    print('Exact checks passed')
