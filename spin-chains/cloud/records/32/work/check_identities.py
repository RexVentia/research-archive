"""Independent exact checks of the replica identity, normalization and leakage estimates."""
from fractions import Fraction as F
from itertools import permutations
from math import comb, factorial
import sympy as sp

I=sp.eye(2); z=sp.diag(1,-1)

def perm_matrix(p):
    m=sp.zeros(8)
    for i in range(8):
        x=[(i>>(2-j))&1 for j in range(3)]
        k=sum(x[q]<<(2-j) for j,q in enumerate(p));m[k,i]=1
    return m

sym=sum((perm_matrix(p) for p in permutations(range(3))),sp.zeros(8))/6
j=2*sym-sp.eye(8);assert sym**2==sym and j**2==sp.eye(8)
x,y,zs=sp.symbols('x y z',real=True);rho=sp.Matrix([[1+zs,x-sp.I*y],[x+sp.I*y,1-zs]])/2
rr=sp.kronecker_product(rho,rho,rho);assert sp.simplify(sp.trace(j*rr)-(x*x+y*y+zs*zs))==0
assert sp.simplify(sp.trace(sp.kronecker_product(z,z,I)*rr)-zs**2)==0
for m in range(2,100):assert F(1,2*m*(2*m-1))<=F(1,4*m*(m-1))
# Uniform centered box convolutions for the integrals of sinc^(2n), in units of pi.
for n,expected in [(1,F(1)),(2,F(2,3)),(3,F(11,20))]:
    integral=sum((-1)**k*comb(2*n,k)*(2*n-2*k)**(2*n-1) for k in range(n))
    assert F(integral,2**(2*n-1)*factorial(2*n-1))==expected
assert F(2,5*3**5)/(F(11,20)*F(314159,100000))<F(952668,10**9)
print('Three-copy Pauli polynomial and norm identities: exact. Six-box normalization: 11*pi/20. Tail < 0.000952668.')

assert F(1,256)+F(693148,10**6)*3*F(223607,100000)/(9*4**5)<F(442,100000)

# Chebyshev representation of the even binary entropy. Check the coefficient
# identity and the telescoping majorant for every positive k symbolically.
k=sp.symbols('k',integer=True,positive=True)
ck=1/(k*(4*k**2-1))
assert sp.simplify(2*k*ck-(1/(2*k-1)-1/(2*k+1)))==0
half=sp.Rational(1,2)
major=((k-half)**-2-(k+half)**-2)/8
assert sp.simplify((major-ck)*k*(4*k*k-1)**2)==1
swap=sp.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])
assert sp.simplify(sp.trace((2*swap-sp.eye(4))*sp.kronecker_product(rho,rho))-(x*x+y*y+zs*zs))==0
assert F(2,23**2)+F(693148,10**6)*3*F(223607,100000)/(9*4**5)<F(43,10000)
print('Chebyshev entropy coefficients, telescoping tail, two-copy representation and m=11, n=5 budget: verified.')
