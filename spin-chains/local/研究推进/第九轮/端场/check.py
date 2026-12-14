"""Finite rational checks of insertion, conditional parity and signed reconstruction.
The artificial positive input spectrum only tests identities, not the spin dynamics.
"""
from fractions import Fraction as F
from math import comb,prod
from itertools import combinations, product
from pathlib import Path
import json

def d(i,j):return F(abs(i-j),i+j+1)
def paths(n,x,cut):
    rows={}
    for mask in range(2**n):
        s=frozenset(j for j in range(n) if mask>>j&1)
        y=list(x);w=F(1);keep=True
        for j in reversed(range(n)):
            if j in s:
                w/=4**(j+1)
                y=[v*F(j-i,j+i+1) for i,v in enumerate(y)]
            else:
                assert y[j]>0
                keep=keep and y[j]>cut[j]
                w/=2*y[j]
        assert s==frozenset(j for j in range(n) if y[j]==0)
        L=[F(comb(2*j,j),2*4**j)*abs(y[j]) for j in range(n)]
        rows[s]=(w,L,keep)
    return rows

def insertion(n,rows):
    tests=0
    for h in range(1,4):
        for T in combinations(range(n),h):
            left=sum(w for s,(w,L,_) in rows.items() if s.issuperset(T))
            right=sum(w*prod(L[j] for j in T) for w,L,_ in rows.values())*prod(d(i,j) for i,j in combinations(T,2))
            assert left==right
            tests+=1
    return tests

def conditional(rows,groups,external):
    w,L,_=rows[frozenset(external)]
    total=alt=F(0)
    for choices in product(*[[None,*g] for g in groups]):
        T=[i for i in choices if i is not None]
        p=prod(L[i] for i in T)*prod(d(i,j) for i,j in combinations(T,2))
        assert w*p==rows[frozenset(external+T)][0]
        total+=p;alt+=(-1)**len(T)*p
    H=[sum(L[i] for i in g) for g in groups]
    norm=prod(1+t for t in H)
    r=max([F(1,10)]+[abs(1-t)/(1+t) for t in H])
    a=max(1-d(i,j) for g,h in combinations(groups,2) for i in g for j in h)
    e=comb(len(H),2)
    assert total>=norm*(1-a)**e
    assert abs(alt)<=norm*r**len(H)*(1+a/r**2)**e
    return len(groups)

def reconstruction(rows):
    # Nonconstant mock complex-measure density (a real scalar for fixed xi).
    g=F(-5,3)
    z=sum(w for w,_,keep in rows.values() if keep)
    allmass=sum(w for w,_,_ in rows.values())
    assert 0<z<allmass
    signed=sum((-1)**len(s)*w for s,(w,_,keep) in rows.items() if keep)
    rho=signed/z
    assert signed*g==sum(((-1)**len(s)*rho)*((-1)**len(s)*w*g) for s,(w,_,keep) in rows.items() if keep)
    return sum(keep for w,_,keep in rows.values())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    out=[]
    for n in (6,8,10):
        # 1/(1+s) gives distinct, continuous positive coordinates.
        x=[F(2,2*j+3) for j in range(n)]
        rows=paths(n,x,[F(1,100)]*n)
        out.append(dict(n=n,paths=len(rows),insertions=insertion(n,rows),
                        groups=conditional(rows,[[0,1],[2,3],[n-2,n-1]],[4] if n>6 else []),
                        retained=reconstruction(rows)))
    s=json.dumps(out,indent=2)+'\n'
    Path(__file__).with_name('checks.json').write_text(s,encoding='utf-8')
    print(s)

