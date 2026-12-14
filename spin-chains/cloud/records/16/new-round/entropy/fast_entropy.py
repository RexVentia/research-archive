"""Outward integer evaluation of binary entropy at modest working precision."""
from fractions import Fraction as F
B=1<<70
def ceildiv(a,b):return -((-a)//b)
def log12(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    zl=z.numerator*B//z.denominator;zu=ceildiv(z.numerator*B,z.denominator)
    a,b=zl,zu;lo=hi=0
    for j in range(24):
        lo+=a//(2*j+1);hi+=ceildiv(b,2*j+1)
        a=a*zl**2//B**2;b=ceildiv(b*zu**2,B**2)
    # After 24 terms the tail in the atanh series is <= b/[49(1-1/9)].
    hi+=ceildiv(9*b,8*49)
    return F(2*lo,B),F(2*hi,B)
L2=log12(F(2))
def log(x):
    assert 0<x<=1
    k=0
    while x<1:x*=2;k+=1
    a,b=log12(x)
    return a-k*L2[1],b-k*L2[0]
def H(x):
    if x==0 or x==1:return F(0),F(0)
    a,b=log(x);c,d=log(1-x)
    return -x*b-(1-x)*d,-x*a-(1-x)*c
def increasing_entropy(a,b):
    assert 0<=a<=b<=F(1,2)
    unit=10**10
    a=F((a*unit).__floor__(),unit);b=F((b*unit).__ceil__(),unit)
    return H(a)[0],H(b)[1]
