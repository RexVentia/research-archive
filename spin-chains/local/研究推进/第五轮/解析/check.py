"""Exact finite checks for the boundary branch. Python 3, NumPy."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import json
import numpy as np

HERE=Path(__file__).resolve().parent

def algebra(n):
    # Auxiliary bit first. Integer V=3^n V_N and H=2K_N.
    size=2**(n+1)
    t=np.arange(size)
    def swap(i,j):
        return t.reshape([2]*(n+1)).swapaxes(i,j).ravel()
    V=np.eye(size,dtype=np.int64)
    for j in range(n,0,-1):V=V+2*V[swap(0,j)]
    H=np.diag(2*((t>>(n-1))&1))
    I=np.eye(size,dtype=np.int64)
    for j in range(1,n):H+=I-I[swap(j,j+1)]
    W=V[:size//2].T@V[:size//2]
    C=H@W-W@H
    # Last site and auxiliary both in the same arbitrary unnormalized (1,s).
    r=2**(n-1)
    D=C.reshape(2,r,2,2,r,2)
    for k in range(5):
        assert not np.any(sum(D[a,:,b,c,:,d] for a,b,c,d in product((0,1),repeat=4) if a+b+c+d==k))
    return size

def f(z):
    return sum((Q(8,3)*(-1)**x/3**y*z[x]*z[y] for y in range(len(z)) for x in range(y)),Q(0))

def transfer(z,p,forward):
    # Track the joint output of the finite section and the carrier exactly.
    n=len(z)
    v={(z,0):Q(1)} if forward else {(z,0):1-p,(z,1):p}
    for j in (range(n) if forward else reversed(range(n))):
        w={}
        for (s,c),prob in v.items():
            t=s[:j]+(c,)+s[j+1:]
            for key,k in [((s,c),1),((t,s[j]),2)]:
                w[key]=w.get(key,0)+prob*k/3
        v=w
    return v

def check(n,p):
    for z in product((0,1),repeat=n):
        # Conditional mean of F after the finite section. In the unseen tail
        # one random site, with geometric location, receives the carrier c.
        ans=0
        for (s,c),prob in transfer(z,p,True).items():
            alt=sum((-1)**j*a for j,a in enumerate(s))
            ans+=prob*(f(s)+(2*(p+c)*alt+(-1)**n*p*c)/3**n)
        assert ans==0
        backward=transfer(z,p,False)
        for m in range(n+1):
            lhs=sum(prob*(1-c)*(1+2*sum((-1)**j*s[j] for j in range(m)))
                    for (s,c),prob in backward.items())
            H=sum(Q(2,3**(1+j))*z[j] for j in range(m))
            T=sum(Q(2,3**(1+j-m))*z[j] for j in range(m,n))+p/3**(n-m)
            # For this prefix, F-F_{>=m} has only a linear unseen tail.
            head=f(z)-(-1)**m*f(z[m:])/3**m+4*p/3**n*sum((-1)**j*z[j] for j in range(m))
            assert lhs==1-head-(-1)**m*(1-H)*T
    return dict(n=n,p=str(p),forward=2**n,backward=(n+1)*2**n)

def pair():
    c=lambda x,y:Q(8*(-1)**x,3**(y+1))
    for y in range(1,20):
        for x in range(y):
            v=2*(x==0)*c(x,y)
            for i,j in ((x-1,y),(x+1,y),(x,y-1),(x,y+1)):
                if 0<=i<j:v+=c(x,y)-c(i,j)
            assert v==Q(8,3)*c(x,y)
    # sum_{y>=1} y 9^-y = 9/64; sum odd y 3^-y = 3/8.
    assert Q(64,9)*Q(9,64)==Q(8,3)*Q(3,8)==1
    return 190

if __name__=='__main__':
    assert __debug__
    rows=dict(dimensions=[algebra(n) for n in range(1,8)],pair_rows=pair(),
              exact=[check(n,p) for n in range(1,8) for p in (Q(1,4),Q(1,2),Q(3,4))])
    (HERE/'checks.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
    print('PASS',rows['dimensions'],rows['pair_rows'],sum(x['forward']+x['backward'] for x in rows['exact']))
