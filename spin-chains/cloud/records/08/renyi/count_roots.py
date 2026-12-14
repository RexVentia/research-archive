"""Certify exactly two roots for the 7/6 Renyi gap, by interval arithmetic.

For an interval I stored as integer endpoints, its real values are I / 2**100.
Only integer operations are used, including sixth roots. Independent of mpmath.
"""
from fractions import Fraction
from math import isqrt
import csv
from pathlib import Path
Q = 2**100
def floor_root(N,n):
    if N<0: raise ValueError('negative root')
    if n==2:return isqrt(N)
    if not N:return 0
    a=1<<((N.bit_length()+n-1)//n)
    while True:
        b=((n-1)*a+N//(a**(n-1)))//n
        if b>=a:return a
        a=b
def ceil_div(a,b):return -(-a//b)
class I:
    __slots__=('l','h')
    def __init__(self,l,h):self.l,self.h=l,h
    @staticmethod
    def frac(n,d=1):return I(n*Q//d,ceil_div(n*Q,d))
    def __add__(self,o):return I(self.l+o.l,self.h+o.h)
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,o):return self+-o
    def __mul__(self,o):
        vals=[self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h]
        return I(min(vals)//Q,ceil_div(max(vals),Q))
    def __truediv__(self,o):
        if o.l<=0:raise ArithmeticError('division interval is nonpositive')
        return self*I(Q*Q//o.h,ceil_div(Q*Q,o.l))
    def pow(self,n):
        if self.l<0:raise ArithmeticError('input to power interval is negative')
        if not n:return ONE
        div=Q**(n-1)
        return I(self.l**n//div,ceil_div(self.h**n,div))
    def root(self,n):
        if self.l<0:raise ArithmeticError('input to root interval is negative')
        k=Q**(n-1)
        return I(floor_root(self.l*k,n),floor_root(self.h*k,n)+1)
ZERO,ONE,TWO,FOUR,SIX=[I.frac(v) for v in (0,1,2,4,6)]
A=I.frac(7,6)
# Interval first derivatives with respect to t.
class J:
    __slots__=('v','d')
    def __init__(self,v,d=ZERO):self.v,self.d=v,d
    def __add__(self,o):return J(self.v+o.v,self.d+o.d)
    def __neg__(self):return J(-self.v,-self.d)
    def __sub__(self,o):return self+-o
    def __mul__(self,o):return J(self.v*o.v,self.d*o.v+self.v*o.d)
    def __truediv__(self,o):
        v=self.v/o.v
        return J(v,(self.d-v*o.d)/o.v)
    def root(self,n):
        v=self.v.root(n)
        return J(v,self.d/(I.frac(n)*v.pow(n-1)))
    def pow(self,n):
        return J(self.v.pow(n),I.frac(n)*self.v.pow(n-1)*self.d)
    def seven_sixths(self):
        r=self.v.root(6)
        return J(self.v*r,A*r*self.d)
def scaled_gap(t):
    t=J(t,ONE)
    x=t.pow(6)
    def f(c):
        s=(J(ONE)-x*c).root(6)
        p=J(ONE)
        for _ in range(5):p=p*s+J(ONE)
        ratio=J(ONE)+s.pow(6)/p
        return t*c.seven_sixths()-c*ratio
    def moments(p,u):
        # Evaluate p-u-p^2 x as (initial determinant) + p^2(1-x).
        # When this determinant vanishes at x=1 the enclosure is still positive.
        p=Fraction(*p)
        det0_exact=p*(1-p)-Fraction(*u)
        det0=I.frac(det0_exact.numerator,det0_exact.denominator)
        p=I.frac(p.numerator,p.denominator)
        z=J(det0)+J(p.pow(2))*(J(ONE)-x)
        rad=J(ONE)-J(FOUR)*x*z
        c=J(TWO)*z/(J(ONE)+rad.root(2))
        return f(c),f(J(p))
    ra,da=moments((1,10),(9,100))
    rb,db=moments((1,2),(49,400))
    return ra+db-rb-da+x*(ra*db-rb*da)
def certify(lo,hi,component,sign):
    stack=[(lo,hi,0)]
    leaves=0
    depth=0
    while stack:
        a,b,d=stack.pop()
        m=(a+b)//2
        try:
            g=scaled_gap(I(a,b))
            if component=='D':
                mid=scaled_gap(I(m,m)).v
                enc=mid+g.d*I(a-m,b-m)
            else:enc=g.d
            ok=enc.l>0 if sign>0 else enc.h<0
        except ArithmeticError:ok=False
        if ok:
            leaves+=1;depth=max(depth,d)
        elif d>=35:
            raise ArithmeticError((component,sign,a/Q,b/Q))
        else:
            stack.extend([(a,m,d+1),(m,b,d+1)])
    return leaves,depth
def main():
    edges=[0,745,760,945,958,1000]
    tests=[('D',-1),('derivative',1),('D',1),('derivative',-1),('D',-1)]
    table=[]
    for (aa,bb),(comp,sgn) in zip(zip(edges,edges[1:]),tests):
        lo=aa*Q//1000;hi=ceil_div(bb*Q,1000)
        n,d=certify(lo,hi,comp,sgn)
        print(aa,bb,comp,sgn,n,d,flush=True)
        table.append((aa,bb,comp,sgn,n,d))
    with Path(__file__).with_name('root_count_certificate.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(('1000*t_left','1000*t_right','component','sign','certified_leaves','max_bisection_depth'));writer.writerows(table)
if __name__=='__main__':main()
