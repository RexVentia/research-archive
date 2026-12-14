"""High-precision check, with exact integer Taylor coefficients, for the two-spin collision tail."""
from itertools import combinations
from math import factorial
from pathlib import Path
import csv
import numpy as np
import mpmath as mp

def work(xs,ds,ts,order=150):
    n=max(xs)+order+2
    states=list(combinations(range(n),2));idx={a:i for i,a in enumerate(states)}
    # All relevant Taylor coefficients equal the infinite ones by finite range.
    gather={1:sorted(set([*ds,*xs])),2:sorted({(d,x) for d in ds for x in xs})}
    coeff={}
    for q in (1,2):
        codes=[(j,) for j in range(n)] if q==1 else states
        index={x:k for k,x in enumerate(codes)} if q==1 else idx
        sz=len(codes);diag=np.empty(sz,dtype=object)
        edges=[np.arange(sz,dtype=int) for _ in range(2*q)]
        for i,b in enumerate(codes):
            deg=0
            for a,pos in enumerate(b):
                for l,inc in enumerate((-1,1)):
                    dest=pos+inc
                    if dest<0 or dest>=n or dest in b:continue
                    new=list(b);new[a]=dest
                    edges[2*a+l][i]=index[tuple(new)]
                    deg+=1
            # A missing directed edge is represented by a self-loop below.
            diag[i]=2*q+int(0 in b)
        val=np.ones(sz,dtype=object)
        for x in gather[q]:
            coeff[(q,x)]=[]
        for k in range(order+1):
            for x in gather[q]:
                i=index[(x,) if q==1 else x]
                coeff[(q,x)].append(val[i])
            if k<order:
                new=diag*val
                for edge in edges:new-=val[edge]
                val=new
    out=[]
    for t in ts:
        for d in ds:
            for x in xs:
                # Work at t real. Multipliers combine -it/2 because matrix was 2K.
                def total(key):
                    return mp.fsum(v*(-mp.j*t/2)**k/factorial(k) for k,v in enumerate(coeff[key]))
                h=total((2,(d,x)))-total((1,d))*total((1,x))
                # d=0 at t=j_{1,1}. F=e^{-it}2J_1(t)/t vanishes simply.
                # Its first derivative at the root is e^{-it}2J_0(t)/t.
                u=mp.exp(-mp.j*t)*2*mp.besselj(0,t)/t
                sk=-mp.mpf('0.25')*mp.j**x*mp.exp(-mp.j*t)*mp.mpf(t)**(x+3)/(2**(x-1)*factorial(x+3))
                ratio=h/(u*sk)
                out.append((t,d,x,float(ratio.real),float(ratio.imag),float(abs(ratio-1))))
    return out
if __name__=='__main__':
    mp.mp.dps=210
    rows=work([8,16,24,32,40,48,56,64,72,80,88,96],[0],[mp.besseljzero(1,1)],order=200)
    with Path(__file__).with_name('zero-mode-numerics.csv').open('w',newline='') as stream:
        wr=csv.writer(stream);wr.writerow(('theta','fixed_d','remote_x','exact_series_over_leading_real','exact_series_over_leading_imag','absolute_relative_error'));wr.writerows(rows)
    for r in rows: print(r[1:])
