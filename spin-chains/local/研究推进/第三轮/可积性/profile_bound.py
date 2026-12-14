"""Rational bounds for the classical reference constant only.
All truncations used in this file are accounted for in the note.
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import json

a,b=F(23,10),F(27,10)
mass=1/a-1/b
k=F(9394372786996513,10**16)  # checked below
grid=10**25
m=7


def down(x):
    return F((x*grid).__floor__(),grid)


def up(x):
    return -down(-x)


def check_k():
    def atan(x):
        s=sum((-1)**n*x**(2*n+1)/(2*n+1) for n in range(16))
        return s,s+x**33/33
    u,v=atan(F(1,5))
    w,z=atan(F(1,239))
    pl,pu=16*u-4*z,16*v-4*w
    y=F(1,3)
    ll=2*sum(y**(2*n+1)/(2*n+1) for n in range(20))
    lu=ll+2*y**41/(41*(1-y*y))
    assert (k-F(1,10**14))**2<4*ll/pu<4*lu/pl<(k+F(1,10**14))**2


def expneg(x):
    assert x>=0
    j=0
    while x>1:
        x/=2
        j+=1
    # Alternating degree 25 lower and degree 24 upper bound.
    v=F(1)
    for n in range(24,0,-1):
        v=1-v*x/n
    lo,hi=down(v-x**25/factorial(25)),up(v)
    for _ in range(j):
        lo,hi=down(lo*lo),up(hi*hi)
    return lo,hi


def weight(x,y):
    # Add a quadratic lower bound on the gap above the secant.
    # Use that common s interval for every point of [x,y].
    r,t=1/x,2/y
    if t<=r:
        return F(0)
    def tail(c,s):
        m1=s+1/c
        m2=s*s+2*s/c+2/(c*c)
        fac=(m1+r*t+(-m2+(r*r+t*t)*m1-r*r*t*t)/(2*t*(r+t)))/c
        lo,hi=expneg(c*s)
        return min(lo*fac,hi*fac),max(lo*fac,hi*fac)
    val=tail(a,r*r)[0]-tail(a,t*t)[1]-tail(b,r*r)[1]+tail(b,t*t)[0]
    return max(F(0),down((y-x)*val/((r+t)*mass)))


def mat(x,v):
    z,n,w=v
    return (k*n,-k*z+x*w,-x*n)


def lin(v):
    return (0,v[2],-v[1])


def step(x,h,v):
    p=[v]
    for j in range(1,m+1):
        p.append(tuple((u+w)/j for u,w in zip(mat(x,p[-1]),lin(p[-2]) if j>1 else (0,0,0))))
    # Defect from highest two powers. True evolution is orthogonal.
    loss=sum(abs(u+w) for u,w in zip(mat(x,p[-1]),lin(p[-2])))*h**(m+1)/(m+1)
    loss+=sum(map(abs,lin(p[-1])))*h**(m+2)/(m+2)
    loss+=F(3,grid)+h/F(10**14)
    return tuple(down(sum(p[j][l]*h**j for j in range(m+1))) for l in range(3)),up(loss)


def bounds(n):
    check_k()
    v=(F(1),F(0),F(0))
    err=lo=comp=covered=F(0)
    h=F(1,n)
    for j in range(16*n):
        x=j*h
        if x>=F(1,4):
            w=weight(x,x+h)
            covered+=w
            zhi=min(F(1),abs(v[0])+err+h)
            zlo=max(F(0),abs(v[0])-err-h)
            lo+=down(w*(1-zhi**2))
            comp+=down(w*zlo**2)
        v,cost=step(x,h,v)
        err+=cost
    assert 0<lo<1-comp<1
    return dict(mesh=n,lower=str(down(lo)),upper=str(up(1-comp)),
                decimal=[float(lo),float(1-comp)],mass_lower=float(covered),end_error=float(err))


if __name__=='__main__':
    result=[bounds(n) for n in (64,256)]
    print(result)
    (Path(__file__).parent/'profile_bound.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
