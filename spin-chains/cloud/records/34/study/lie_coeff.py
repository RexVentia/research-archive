"""Exact coefficient of degree four of S'(v)S(v)^(-1)+iK, boundary included.
Represent a Pauli word as X^a Z^b. Recurrence uses integer normalization
8^k k!, so commutators with four times a local generator are integral.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from functools import cache
from collections import defaultdict
import json
from pathlib import Path
import numpy as np

def generator(i):
    if i==0:return {(0,0):2,(0,1):-2}
    mask=3<<(i-1)
    return {(0,0):1,(mask,0):-1,(mask,mask):1,(0,mask):-1}

def commute(g,poly):
    res=defaultdict(int)
    for (a,b),v in g.items():
        for (x,z),w in poly.items():
            diff=((z&a).bit_count()-(b&x).bit_count())%2
            if diff: res[(a^x,b^z)]+=2*((-1)**((b&x).bit_count()%2))*v*w
    return {i:v for i,v in res.items() if v}
def add(dest,poly,c=1):
    for key,v in poly.items():dest[key]=dest.get(key,0)+c*v
def anchor(n,j,k):
    word=list(range(n))+list(reversed(range(n)))
    total={}
    for end in (j,2*n-1-j):
        co=[generator(j)]+[{} for _ in range(k)]
        for idx in reversed(word[:end]):
            if abs(idx-j)>k:continue
            g=generator(idx);res=[dict(h) for h in co]
            for m,h in enumerate(co[:-1]):
                v=h
                for r in range(1,k-m+1):
                    v=commute(g,v)
                    if not v:break
                    add(res[m+r],v,comb(m+r,r))
            co=res
        add(total,co[k])
    # Total / (8 * 8^k k!). Each anchor term has prefactor P_j/2 and P_j=g/4.
    return {key:v for key,v in total.items() if v}
def pieces(n,k):
    # In the bulk use one anchor and translate. At distance k from f the actual field must be kept.
    ref=k+2
    bulk=anchor(2*k+5,ref,k)
    total={}
    for j in range(n):
        if k+1<=j<=n-1-k:
            shift=j-ref
            if shift>=0:z={(a<<shift,b<<shift):v for (a,b),v in bulk.items()}
            else:z={(a>>(-shift),b>>(-shift)):v for (a,b),v in bulk.items()}
        else:z=anchor(n,j,k)
        add(total,z)
    locals_=[{} for _ in range(n)]
    for (a,b),v in total.items():
        if not v:continue
        mask=a|b
        assert mask
        i=(mask&-mask).bit_length()-1
        locals_[i][a>>i,b>>i]=v
    return locals_

@cache
def local_bound(poly,k):
    if not poly:return F(0)
    width=max((a|b).bit_length() for a,b,v in poly)
    assert width<=k+2
    den=8**(k+1)*factorial(k)
    rows=range(1<<width)
    # Basis Hamming-weight blocks, entries and row sums exact integers.
    max_norm4=0
    for weight in range(width+1):
        bits=[s for s in rows if s.bit_count()==weight]
        mat={}
        for s in bits:
            row={}
            for a,b,v in poly:
                i=s^a
                row[i]=row.get(i,0)+v*((-1)**((b&s).bit_count()%2))
            mat[s]={i:w for i,w in row.items() if w}
        assert all(i.bit_count()==weight for row in mat.values() for i in row)
        assert all(mat[i][s]==((-1)**k)*w for s,row in mat.items() for i,w in row.items())
        def square(A):
            R={}
            for i,row in A.items():
                rr=defaultdict(int)
                for j,v in row.items():
                    for q,w in A[j].items():rr[q]+=v*w
                R[i]={j:w for j,w in rr.items() if w}
            return R
        four=square(square(mat))
        max_norm4=max(max_norm4,max(sum(abs(w) for w in row.values()) for row in four.values()))
    # Absolute fourth-root ceiling on a fixed grid
    scale=10**12
    v=isqrt(isqrt(max_norm4*scale**4))
    return F(v+(v**4!=max_norm4*scale**4),scale*den)
def bound(n,k):
    return sum(local_bound(tuple(sorted((a,b,v) for (a,b),v in pol.items())),k) for pol in pieces(n,k))
if __name__=='__main__':
    import sys
    for key in sys.argv[1:] or ['114:4','114:5']:
        n,k=map(int,key.split(':'));v=bound(n,k)
        print(n,k,v,float(v),flush=True)
