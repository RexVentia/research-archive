"""Continuous moving-shell bounds on replayed short intervals from 50."""
import sys,csv
from pathlib import Path
from fractions import Fraction as F
from math import factorial,prod
from functools import cache
folder=Path(__file__).resolve().parent;base=folder.parents[1]/'next-certs'
sys.path.insert(0,str(folder.parent))
from shell import calc,outward,localcut
from latecheck import energy_strang,charge_constant
from continue_witness import refined_start, errors,tail
sys.path.insert(0,str(base/'next-shell'))
from tube import bernstein,poly_roots
def getrows(num,ss,r,n):
    with (folder/f'run_{num}_{n}_{ss}_{r}.csv').open() as f:return {F(z['t']):z for z in csv.DictReader(f) if z['wall_s']}
def e0(num,start):
    if start==50:return refined_start(num,True)
    _,ee=errors(num,F(start),local=True);return sum(ee)+F(1,10**12)
def node_radius(row,p,ss,n,theta,start):
    return e0(p,start)+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+energy_strang(n,ss,theta-start,F(p,4),charge_constant(F(p,4)))
@cache
def basis(k,mode):
    # quarter unit cells broken into 8. Legitimate even loose fourth derivative bound <16 from archived two-copy energy moments.
    left,right=F(k,8),F(k+1,8);xs=list(range(mode,mode+4));weights=[];signs=[]
    for y in xs:
        others=[x for x in xs if x!=y];s=F(1,prod(y-x for x in others))
        weights.append(bernstein([a*s for a in poly_roots(others)],4,left,right));signs.append(s*prod(F(1,2)-x for x in others)>0)
    sg=1 if prod(F(1,2)-x for x in xs)>0 else -1
    rem=bernstein([F(a*sg)*16/(factorial(4)*4**4) for a in poly_roots(xs)],4,left,right)
    return xs,weights,signs,rem
def lower(nodes,t,d,k,mode):
    xs,ww,sg,rem=basis(k,mode);res=[-x for x in rem]
    for x,w,pos in zip(xs,ww,sg):
        l,h=nodes[t+F(x,4),d];z=l if pos else h
        res=[u+s*z for u,s in zip(res,w)]
    return min(res)
def compute(start,n,ss,rA,rB):
    a=getrows(2,ss,rA,n);b=getrows(1,ss,rB,n);ts=sorted(set(a)&set(b));ds=range(6,24)
    if len(ts)<4:return
    end=ts[-1];ds_end=max(j for j in ds if (2*j+1)**2<=16*end)+1
    cut=product_bound(n,ds_end,end.__ceil__(),F(1,2))
    nodes={}
    def down(z):return F((z*10**10).__floor__(),10**10)
    for t in ts:
        rs={2:(a[t],node_radius(a[t],2,ss,n,t,start)),1:(b[t],node_radius(b[t],1,ss,n,t,start))}
        for d in ds:
            if d<=ds_end:
                lo,hi=calc(rs,d,cut);nodes[t,d]=(down(lo),-down(-hi))
    out=folder/f'cells_{start}.csv'
    with out.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('left','right','first','last','m_lower'))
        for t in ts[:-1]:
            modes=[m for m in (-2,-1,0) if t+F(m,4)>=ts[0] and t+F(m+3,4)<=ts[-1]]
            for k in range(8):
                l=t+F(k,32);h=l+F(1,32)
                sites=[j for j in ds if 4*l<=(2*j+1)**2<=16*h]
                r=min(max(lower(nodes,t,d,k,m) for m in modes) for d in sites)
                w.writerow([l,h,sites[0],sites[-1],outward(r,False)])
    print(out,end,'tail',float(cut))
from echo import product_bound
if __name__=='__main__':compute(*map(int,sys.argv[1:]))
