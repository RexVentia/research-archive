"""Rational check of the supporting plane. No floating point."""
from fractions import Fraction as F
from math import isqrt
G=10**24
class I:
    def __init__(s,l,h=None):
        if isinstance(l,I):s.l,s.h=l.l,l.h;return
        s.l=F((F(l)*G).__floor__(),G);s.h=F((F(l if h is None else h)*G).__ceil__(),G)
    def __add__(s,t):
        t=I(t);return I(s.l+t.l,s.h+t.h)
    __radd__=__add__
    def __neg__(s):return I(-s.h,-s.l)
    def __sub__(s,t):return s+-I(t)
    def __rsub__(s,t):return I(t)+(-s)
    def __mul__(s,t):
        t=I(t);p=[x*y for x in (s.l,s.h) for y in (t.l,t.h)]
        return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(s,t):
        t=I(t);assert t.l>0
        return s*I(1/t.h,1/t.l)
def root(x):
    x=I(x);return I(F(isqrt(int(x.l*G*G)),G),F(isqrt(int(x.h*G*G))+1,G)
    )
def log(x):
    x=I(x);assert x.l>0
    for _ in range(5):x=root(x)
    u=(x-1)/(x+1)
    assert max(abs(u.l),abs(u.h))<=F(1,4)
    v=I(0)
    for j in reversed(range(24)):v=I(F(1,2*j+1))+u*u*v
    # 64 (1/4)^49 /(49 (1-1/16)) < 10^-27.
    return 64*u*v+I(-F(1,10**27),F(1,10**27))
def at(x):return (log(1+x)-log(1-x))*F(1,2)
if __name__=='__main__':
    a=I('-.18');v=list(map(I,['.85','-.35','.25']))
    r=root(sum(x*x for x in v));z=v[2]
    y=root(F(22,25))
    k=I(F(3,20))*at(y)/y
    h=log(2)-y*at(y)-log(1-y*y)*F(1,2)
    g=[k+at(a)*F(1,4),-k+at(a)*F(3,4)]+[x*at(r)/r for x in v]
    g[-1]-=at(z)
    c=log((1-r*r)/(1-z*z))*F(1,2)-log(2)+log(1-a*a)*F(1,2)+h-k*F(4,5)
    approx=list(map(F,['.22983','-.41181','1.65913','-.68317','.23257']))
    loss=sum(max(abs(b.l-x),abs(b.h-x)) for b,x in zip(g,approx))
    assert c.l-loss>-F('1.94984')
    print('lower intercept after coefficient rounding',float(c.l-loss))

