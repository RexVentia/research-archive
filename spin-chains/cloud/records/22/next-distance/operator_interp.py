"""Trace-norm interpolation of a projector expectation from its observed time nodes."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,prod
import numpy as np
from first_interp import points,gap,window,lag
from first_window import c
from energy import sqceil
from check import tail
from pathlib import Path
@lru_cache(maxsize=1)
def moments():
    n=14;m=52;ix=np.arange(1<<n)
    perms=[ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    w=[np.ones(len(ix),dtype=object),np.array([3**(n-int(x).bit_count()) for x in ix],dtype=object)]
    v=np.ones(len(ix),dtype=object);out=[[],[]]
    for k in range(m+1):
        for j,den in enumerate([2,4]):
            out[j].append(F(int(w[j]@v),den**n*2**k))
        if k<m:
            h=2*(ix&1)*v
            for pm in perms:h=h+v-v[pm]
            v=h
    return out
def down(q):
    grid=10**22
    return F(q.numerator*grid//q.denominator,grid)
def up(q):return -down(-q)
@lru_cache(maxsize=None)
def kernel(p,t):
    t=abs(t)
    if not t:return F(1),F(1)
    mu=moments()[0 if p==F(1,2) else 1];m=len(mu)-1
    a=F(0);b=F(0);power=F(1)
    for j in range(m):
        x=mu[j]*power
        if j%2:b+=x if j%4==1 else -x
        else:a+=x if j%4==0 else -x
        power*=t/(j+1)
    center=down(a*a+b*b)
    # Uniform finite-to-infinite comparison on the entire 2.5 time interval.
    # Also works between any longer finite chain and the N=14 dynamics.
    err=mu[m]*power+tail(14,F(5,2),p)
    pad=up((2+err)*err)+F(1,10**22)
    return max(F(0),center-pad),min(F(1),center+pad)
@lru_cache(maxsize=None)
def operator_weights(p,part,bins,copies):
    m=6
    x=F(2*part+1,2*bins)
    nodes=list(range(-2,4))
    ws=[prod((x-j)/(i-j) for j in nodes if i!=j) for i in nodes]
    # A tiny floating-point solve only proposes rational interpolation weights.
    # The residual norm below certifies the accepted values directly.
    kn=lambda t:sum(kernel(p,abs(F(t))))/2
    gg=np.array([[float(kn(F(i-j,2))**copies) for j in nodes] for i in nodes])
    kk=np.array([float(kn((x-i)/2)**copies) for i in nodes])
    aug=np.ones((m+1,m+1));aug[:m,:m]=gg+np.eye(m)*1e-9;aug[-1,-1]=0
    sol=np.linalg.solve(aug,np.r_[kk,1])[:m]
    if sum(abs(sol))<2.3:
        ws=[F(round(float(val)*10**11),10**11) for val in sol[:-1]]
        ws.append(1-sum(ws))
    # Merge target and source nodes into a single signed coefficient list.
    tt=[x]+list(map(F,nodes));a=[F(1)]+[-w for w in ws]
    val=F(0)
    for i in range(m+1):
        for j in range(i+1):
            weight=a[i]*a[j]*(1 if i==j else 2)
            l,h=kernel(p,abs(tt[i]-tt[j])/2)
            val+=weight*((h if weight>=0 else l)**copies)
    assert val>=0
    # Subtract I/2 from O since 1-sum(w)=0. Rank of the operator difference <=m+1.
    shift=F(1,4*bins)*sqceil(copies*p*(1-p))
    return ws,sqceil((m+1)*val)/2+shift
@lru_cache(maxsize=None)
def package(nm,j,d):
    return [points(nm,F(j+i,2),d) for i in range(-2,4)]
def one(nm,j,d,k,bins):
    p=F(1,2) if nm=='Anew' else F(1,4);tab=package(nm,j,d)
    out=[]
    for i,top in [(0,F(1)),(1,F(1,4))]:
        ws,er=operator_weights(p,k,bins,i+1)
        lo=sum(w*(v[i][0] if w>=0 else v[i][1]) for w,v in zip(ws,tab))-er
        hi=sum(w*(v[i][1] if w>=0 else v[i][0]) for w,v in zip(ws,tab))+er
        out.append((max(F(0),lo),min(top,hi)))
    return out
def run(d,stop,bins=60):
    lows=[]; out=[]
    for j in range(2*stop):
        l=F(j,2);r=l+F(1,2)
        lower=window(d,l,r)
        if lower<=0 and j>=2:
            lower=max(lower,min(gap(one('Anew',j,d,k,bins),one('Bnew',j,d,k,bins)) for k in range(bins)))
        if lower<=0 and j>=4:
            from first_interp import cell
            lower=max(lower,cell(d,j))
        if lower<=0:break
        lows.append(lower)
        out.append((d,l,r,c.outlo(lower)))
    print('d',d,'positive through',len(lows)/2,'uniform lower',c.outlo(min(lows)),'next lower',float(lower))
    import csv
    with (Path(__file__).parent/f'positive_to_first_{d}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','start','end','G_lower']);w.writerows(out)
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 60)
