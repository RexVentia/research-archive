"""Certify every time in each dyadic-shell cell by centered, eight-node interpolation."""
from fractions import Fraction as F
from math import comb,factorial,prod
from functools import lru_cache
import sys,csv
import verify as v
from spectral import bound_exact
def mult(a,b):
    z=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def poly_roots(xs):
    a=[F(1)]
    for x in xs:a=mult(a,[-x,1])
    return a
def bernstein(a,n,left,right):
    power=[sum(a[k]*comb(k,j)*left**(k-j)*(right-left)**j for k in range(j,len(a))) for j in range(n+1)]
    return [sum(power[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
@lru_cache(None)
def matrices(n,split,i):
    d=sum(bound_exact(p,n) for p in (F(1,2),F(1,4)))
    # dimensionless x in [0,1]; time step 1/2
    xs=list(range(1-n//2,n//2+1))
    left,right=F(i,split),F(i+1,split)
    weights=[];signs=[]
    for y in xs:
        ys=[x for x in xs if x!=y]
        scale=F(1,prod(y-x for x in ys))
        weights.append(bernstein([a*scale for a in poly_roots(ys)],n,left,right))
        signs.append(scale*prod(F(1,2)-x for x in ys)>0)
    sg=1 if prod(F(1,2)-x for x in xs)>0 else -1
    rem=bernstein([F(a*sg)*d/(factorial(n)*2**n) for a in poly_roots(xs)],n,left,right)
    return xs,weights,signs,rem
def cell(bounds,t,j,n,split,idx):
    xs,ww,signs,rem=matrices(n,split,idx)
    lo=rem.copy();hi=rem.copy()
    lo=[-v for v in lo]
    for x,w,pos in zip(xs,ww,signs):
        a,b=bounds[t+F(x,2),j]
        if not pos:a,b=b,a
        lo=[u+s*a for u,s in zip(lo,w)]
        hi=[u+s*b for u,s in zip(hi,w)]
    return min(lo),max(hi)
def scan(n=8,split=4):
    aa,bb=v.load(2),v.load(1)
    times=sorted(aa.keys()&bb.keys())
    ds=list(range(3,17))
    bounds={(t,j):z for t in times if t>=13 for j,z in zip(ds,v.margins(aa[t],bb[t],ds,F(0)))}
    rows=[]
    for t in times:
        if t<15 or t+F(n,4)>times[-1]:continue
        for idx in range(split):
            left=t+F(idx,2*split);right=t+F(idx+1,2*split)
            sites=[j for j in ds if 4*left<=(2*j+1)**2<=16*right]
            box=[cell(bounds,t,j,n,split,idx) for j in sites]
            # For the L statement use fixed declared groups; dynamical sites may switch within a cell.
            rows.append((left,right,sites[0],sites[-1],v.b.outward(min(a for a,b in box),False),v.b.outward(v.low_L(box),False)))
    with (v.HERE/'tube.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('left','right','first','last','m_lo','L_fixed_lo'));w.writerows(rows)
    for col in (4,5):
        runs=[];start=None
        for row in rows:
            if F(row[col])>0:
                if start is None:start=row[0];worst=F(row[col])
                end=row[1];worst=min(worst,F(row[col]))
            elif start is not None:runs.append((start,end,worst));start=None
        if start is not None:runs.append((start,end,worst))
        print(col,[(str(a),str(b),str(c)) for a,b,c in sorted(runs,key=lambda x:x[1]-x[0],reverse=True)[:6]],flush=True)
if __name__=='__main__':scan()
