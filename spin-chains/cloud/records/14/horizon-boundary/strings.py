"""Exact half-line matrix elements, with a finite-interval independent test."""
from fractions import Fraction as F
from math import prod, sqrt
from itertools import combinations
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix

def gaps(k):
    return [F(2*i-3,2*k-1) for i in range(1,k+1)]

def norm2(k):
    return prod(1-x*x for x in gaps(k))

def scaled_matrix(k, xmax):
    a=gaps(k)+[F(1)]
    b=gaps(k+1)
    vac=[x*y for x,y in zip(a,b)]
    tail=[prod(1/(1-a[i]*b[i+1]) for i in range(q,k)) for q in range(k+1)]
    left=[F(1)]+[F(0)]*k
    for d in range(xmax+1):
        yield sum(left[q]*a[q]*tail[q] for q in range(k+1))
        left=[left[q]*vac[q]+(left[q-1] if q else 0) for q in range(k+1)]

def sector(k,L):
    sets=list(combinations(range(L),k))
    index={c:i for i,c in enumerate(sets)}
    rr=[]; cc=[]; vv=[]
    weights=np.empty(len(sets)); b=np.array(gaps(k),dtype=float)
    for n,c in enumerate(sets):
        ix=set(c)
        zz=1. if 0 in ix else 0.
        for site in c:
            for r in (site-1,site+1):
                if 0<=r<L and r not in ix:
                    dest=tuple(sorted((ix-{site})|{r}))
                    rr.append(index[dest]);cc.append(n);vv.append(-.5)
                    zz+=.5
        rr.append(n);cc.append(n);vv.append(zz)
        d=np.diff(np.array((-1,)+c))-1
        weights[n]=np.prod(b**d)
    return sets,index,coo_matrix((vv,(rr,cc)),shape=(len(sets),len(sets))).tocsr(),weights*sqrt(float(norm2(k)))

root=Path(__file__).parent
with (root/'matrix-elements.csv').open('w',newline='') as out:
    wr=csv.writer(out)
    wr.writerow(['d','M2_over_C2C3','M3_over_C3C4','M2','M3','coherence_sq_contrast_at_zero'])
    for d,(a,b) in enumerate(zip(scaled_matrix(2,40),scaled_matrix(3,40))):
        A=float(a)*sqrt(float(norm2(2)*norm2(3)))
        B=float(b)*sqrt(float(norm2(3)*norm2(4)))
        wr.writerow([d,str(a),str(b),A,B,4*A*B/9])
        if d<5: print(d,str(a),str(b),A,B,4*A*B/9)
if __name__=='__main__':
    L=28
    info={}
    for k in (2,3,4):
        sets,idx,H,v=sector(k,L); energy=F(2*k,2*k-1)
        resid=H@v-float(energy)*v
        inner=[i for i,sites in enumerate(sets) if sites[-1]<L-1]
        assert np.max(abs(resid[inner]))<1e-13
        info[k]=(sets,idx,v)
        print('bulk action error, right boundary error, norm',k,np.max(abs(resid[inner])),np.linalg.norm(resid),np.linalg.norm(v))
    for k in (2,3):
        sets,idx0,v=info[k]
        _,idx1,w=info[k+1]
        a=list(scaled_matrix(k,10))
        for d in (0,1,2,3,5,10):
            overlap=sum(v[i]*w[idx1[tuple(sorted(c+(d,)))]] for i,c in enumerate(sets) if d not in c)
            expected=float(a[d])*sqrt(float(norm2(k)*norm2(k+1)))
            print('M',k,d,expected,overlap,abs(expected-overlap))
