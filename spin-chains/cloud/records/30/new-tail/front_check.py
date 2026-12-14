"""Positive rational enclosures for the asymptotic constants in front.md."""
from fractions import Fraction as F
from math import factorial, isqrt
c,a,g=F(1783,1000),F(6,5),F(18,100)
q=F(94051379304,10**13)
def elo(x):
    return sum(x**i/factorial(i) for i in range(30))
r2=(2*c)**3
k=F(isqrt(r2.numerator*10**26//r2.denominator),10**13)
m=1-2/elo(2*a-g)
gain=m*m*(1/(2*a)-1/(2*a+k))
assert gain>F(1882,10000)>g
assert elo(2*k/3+g-F(28,10000))*q>1
print('loss > .1882 and entropy-exponent margin > .0028')

# Finite-distance proof: the moment estimate is monotone up to the target time.
def exponent(mu):
    return 2*k/3+3*k*mu*mu/20
def loss(mu):
    b=2*a+mu
    v=k*(1-mu*mu/2)
    return min(g,m*m*(1-mu*mu/12)*v/(b*(b+v)))
def check(z):
    return elo(z-F(28,10000))*q>1
for j in range(43):
    assert check(exponent(F(j,100))+loss(F(j+1,100)))
assert check(exponent(F(43,100)))
print('all 43 parameter cells and the remaining pure-exponent interval passed')
