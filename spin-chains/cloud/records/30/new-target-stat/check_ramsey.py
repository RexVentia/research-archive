"""Exact local moments for the connected Ramsey readout in the two actual preparations."""
from fractions import Fraction as F
from itertools import product
from math import comb
import sympy as s
import numpy as np

def check(d,p):
    # In the physical computational basis the initial wave-function factor
    # can be divided out exactly. The squared weights are Bernoulli(p).
    n=d+2
    x=np.arange(1<<n)
    moves=[x^((((x>>j)^(x>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    weights=[p.numerator**i.bit_count()*(p.denominator-p.numerator)**(n-i.bit_count()) for i in map(int,x)]
    # H is multiplied by 2, chi by denominator(p).
    left=np.array([w*(p.denominator*((int(i)>>d)&1)-p.numerator)
                   for i,w in zip(x,weights)],dtype=object)
    fw=np.ones(len(x),dtype=object)
    for k in range(d+2):
        moment=F(int(left@fw),p.denominator**(n+1)*2**k)
        assert moment==(p*(1-p)*F(-1,2)**d if k==d+1 else 0)
        out=2*(x&1)*fw
        for indices in moves:out+=fw-fw[indices]
        fw=out

for d in range(10):
    for p in [F(1,2),F(1,4)]:
        check(d,p)
x=s.symbols('x')
for k in range(12):
    r=sum((-1)**j*(j+1)*x**j for j in range(k))+(-1)**k*x**k*(k+1+k*x)/(1+x)**2
    assert s.cancel(r-(1+x)**-2)==0
print('Bernoulli integer moment calculation passed for d=0,...,9 at both original p, and 12 orders of kernel remainder.')
