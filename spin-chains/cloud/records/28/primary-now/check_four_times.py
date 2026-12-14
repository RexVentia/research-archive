"""Exact certificate of the lower bounds for four equally spaced snapshots.

Python, NumPy for object integers, and SymPy for exact complex matrix algebra.
The four columns below are proposed test vectors. Their quality, including their
approximate derivation, plays no role in the certified inequalities.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sympy as sp
from translated_window import energy_moments

vectors={
    F(1,2): [[(-44,0),(55,10),(-47,-29),(33,29)],
             [(-50,0),(9,-49),(48,15),(-23,44)]],
    F(1,4): [[(-33,0),(57,25),(-25,-57),(0,33)],
             [(-45,0),(19,-51),(50,21),(-31,33)]]}
bounds={F(1,2):F('0.04432'), F(1,4):F('0.02961')}

def gram_lower(p):
    m=energy_moments(p,28)
    V=sp.Matrix([[r+i*sp.I for r,i in v] for v in vectors[p]]).T
    P=(V*(V.H*V).inv()*V.H).applyfunc(sp.expand_complex).applyfunc(sp.simplify)
    assert P==P.H and (P**2-P).applyfunc(sp.expand)==sp.zeros(4)
    def entry(i,j):
        tau=i-j
        return sum(sp.I**k*sp.Rational(m[k+1]-m[k])*tau**k/factorial(k) for k in range(27))/4
    C=sp.Matrix(4,4,entry)
    assert C==C.H
    center=F(((P*C).trace()).expand())
    error=sum(F(abs(i-j)**27,4*factorial(27))*(m[28]+m[27])
                 for i in range(4) for j in range(4))
    assert center-error>bounds[p]
    return center,error

def series_J(x):
    n=90
    lower=sum(x**k/(2*k*(2*k-1)) for k in range(1,n+1))
    return lower,lower+x**(n+1)/(1-x)
def series_derivative(x):
    n=90
    lower=sum(x**(k-1)/((2*(2*k-1))) for k in range(1,n+1))
    return lower,lower+x**n/(1-x)
def upper_log2():
    n=30;r=F(1,3)
    return 2*sum(r**(2*k+1)/(2*k+1) for k in range(n))+2*r**(2*n+1)/(1-r*r)

def entropy_lipschitz():
    x=F(743,1000)
    jx,jxu=series_J(x)
    jl,ju=series_J(F(1,4))
    dl,du=series_derivative(x)
    for u in (0,F(3,4)):
        downtangent=jx+min(dl*(u+F(1,4)-x),du*(u+F(1,4)-x))
        slack=F(151,200)*(1-u)-upper_log2()-ju+downtangent
        assert slack>F(8,10000)
    assert F('3.02')*F('0.00130')<2*bounds[F(1,2)]**2

if __name__=='__main__':
    for p in vectors:
        center,err=gram_lower(p)
        print('p',p,'center',float(center),'certified with error below',float(err),
              'claimed lower bound',str(bounds[p]))
    entropy_lipschitz()
    print('Certified entropy coefficient 3.02; sufficient threshold 0.00130.')
