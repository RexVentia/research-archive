"""Exact Christoffel bound for the mass off the one-magnon spectral curve."""
from fractions import Fraction as F
from functools import lru_cache
import sys
import numpy as np

def krylov(order):
    n=max(3,3*order)
    labels=np.arange(1<<n)
    perms=[labels^((((labels>>j)^(labels>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    def proj(j,v):
        return 2*(labels&1)*v if j==0 else v-v[perms[j-1]]
    def h(v):
        out=proj(0,v)
        for j in range(1,n):out=out+proj(j,v)
        return out
    def q(v):
        out=6*(proj(0,v)+proj(1,v))-6*proj(0,proj(1,proj(0,v)))
        for j in range(n-1):
            def a(w):return proj(j,w)
            def b(w):return proj(j+1,w)
            def y(w):return b(w)+(proj(j+2,w) if j+2<n else 0)
            # C8=-[a,[a,b]]+2[y,[y,a]]
            out=out-a(a(b(v)))+2*a(b(a(v)))-b(a(a(v)))
            out=out+2*(y(y(a(v)))-2*y(a(y(v)))+a(y(y(v))))
        return out
    v=np.ones(len(labels),dtype=object)
    cols=[v]
    for m in range(order):
        hv=h(v);h2=h(hv);v=q(v)-2*h(h2)+6*h2+2*hv
        cols.append(v)
    return labels,cols

def solve(a,b):
    m=[row[:]+[x] for row,x in zip(a,b)]
    for j in range(len(m)):
        assert m[j][j]>0
        piv=m[j][j];m[j]=[x/piv for x in m[j]]
        for i in range(len(m)):
            if i==j:continue
            k=m[i][j]
            m[i]=[v-k*w for v,w in zip(m[i],m[j])]
    return [r[-1] for r in m]

def bounds(labels,cols,p):
    n=len(labels).bit_length()-1
    N0=p.numerator;N1=p.denominator-N0
    weights=np.array([N0**int(x).bit_count()*N1**(n-int(x).bit_count()) for x in labels],dtype=object)
    probs=[weights*col for col in cols]
    def inner(i,j):return F(int(cols[i]@probs[j]),p.denominator**n*8**(i+j))
    gr=[[inner(i,j) for j in range(len(cols))] for i in range(len(cols))]
    vals=[]
    for k in range(1,len(cols)):
        b=gr[0][1:k+1]
        x=solve([r[1:k+1] for r in gr[1:k+1]],b)
        vals.append(sum(q*s for q,s in zip(x,b)))
    return vals

if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 4
    labels,cols=krylov(N)
    for p in (F(1,2),F(1,4)):
        for k,b in enumerate(bounds(labels,cols,p),1):
            print(p,k,b,float(b))
