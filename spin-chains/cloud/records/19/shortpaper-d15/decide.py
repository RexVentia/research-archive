"""Explicit rational enclosures for checked rows. Uses integer logarithm and sqrt."""
import csv,sys
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from local_bounds import local_strang as strang,tail,verify_commutators
D=10**18
def sqrtb(x):
    lo=isqrt(x.numerator*D*D//x.denominator)
    return F(lo,D),F(lo+1,D)
def floorD(x):return x.numerator*D//x.denominator
def ceilD(x):return -floorD(-x)
def unitlog(q):
    assert D<=q<=2*D
    zl=(q-D)*D//(q+D);zh=((q-D)*D+(q+D)-1)//(q+D)
    pl,ph=zl,zh
    sl=sh=0
    for k in range(40):
        m=2*k+1
        sl+=pl//m;sh+=(ph+m-1)//m
        pl=(pl*zl//D)*zl//D;ph=((ph*zh+D-1)//D*zh+D-1)//D
    return 2*sl,2*(sh+2)
LOG2=unitlog(2*D)
def logb(q):
    assert 0<q<=D
    n=0
    while q<D:q*=2;n+=1
    lo,hi=unitlog(q)
    return lo-n*LOG2[1],hi-n*LOG2[0]
@lru_cache(maxsize=50000)
def entropy(q):
    assert 0<=q<=D
    if q in (0,D):return F(0),F(0)
    l,h=logb(q);ll,hh=logb(D-q)
    return F(-q*h-(D-q)*hh,D*D),F(-q*l-(D-q)*ll,D*D)
def phi(x):
    q=(1-x)/2
    return entropy(floorD(q))[0],entropy(ceilD(q))[1]
def face(a,c):
    rl,rh=sqrtb(1-c*c)
    yl,yh=phi(a)
    return yl-phi(rl)[1],yh-phi(min(F(1),rh))[0]
def radius(row,n,s):
    t=F(row['t'])
    # Supersedes the accumulated IEEE positive-sum rounding and the two boundary field gates.
    return F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+strang(n,s,t)+tail(n,t)
def asym(row,n,s,d,extra=F(0)):
    E=radius(row,n,s)+extra;assert E<F(1,4)
    y=F(row[f'y{d}']);u=F(row[f'u{d}']); a=abs(1-2*y);b=2*u
    eps=F(2,10**6)
    al,ah=max(F(0),a-eps),min(F(1),a+eps)
    bl,bh=max(F(0),b-eps),min(F(1),b+eps)
    cl=sqrtb(max(F(0),1-ah**2-bh**2))[0]
    ch=min(F(1),sqrtb(max(F(0),1-al**2-bl**2))[1])
    width=2*E
    a0=max(F(0),al-width);a1=min(F(1),ah+width)
    results=[]
    r0lo=sqrtb(1-ah**2)[0];r0hi=sqrtb(1-al**2)[1]
    pieces=36
    for j in range(pieces):
        l=a0+(a1-a0)*j/pieces;r=a0+(a1-a0)*(j+1)/pieces
        da=max(F(0),l-ah,al-r)
        rad=sqrtb(max(F(0),width*width-da*da))[1]
        low=max(F(0),cl-rad)
        high=min(F(1),ch+rad)
        bho=min(F(1),bh+rad);blo=max(F(0),bl-rad)
        low=max(low,sqrtb(max(F(0),1-r*r-bho*bho))[0])
        high=min(high,sqrtb(max(F(0),1-l*l-blo*blo))[1])
        rlo=sqrtb(1-r*r)[0];rhi=sqrtb(1-l*l)[1]
        if r0lo*rlo>0:
            dr=max(F(0),rlo-r0hi,r0lo-rhi)
            budget=width**2-da**2-dr**2
            if budget<0:continue
            cos0=max(F(-1),1-budget/(2*r0lo*rlo))
            if cos0>=0:
                sine=min(F(1),sqrtb(1-cos0**2)[1])
                low=max(low,rlo*(cl*cos0/r0hi-bh*sine/r0lo))
                high=min(high,rhi*(ch/r0lo+bh*sine/r0lo))
        if high<low:continue
        results.append((face(r,high)[0],face(l,low)[1]))
    assert results
    return min(x for x,_ in results),max(y for _,y in results)
def rows(p,n,s,D):
    return {F(r['t']):r for r in csv.DictReader((Path(__file__).parent/f'run_{p}_{n}_{s}_{D}.csv').open())}
def test(n,s,D,d,t):
    a=rows(2,n,s,D)[t];b=rows(1,n,s,D)[t]
    al,ah=asym(a,n,s,d);bl,bh=asym(b,n,s,d)
    return al-bh,ah-bl,radius(a,n,s),radius(b,n,s)
if __name__=='__main__':
    verify_commutators()
    n,s,rank,d=map(int,sys.argv[1:5]);t=F(sys.argv[5])
    print(n,s,rank,d,t,[round(float(v),8) for v in test(n,s,rank,d,t)])
