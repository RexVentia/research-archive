"""Rational trace-norm bounds on time derivatives and finite time differences."""
import sympy as sp
from math import comb,factorial,prod
from fractions import Fraction as F
from functools import lru_cache
@lru_cache(None)
def mu_two_copy(p,n):
    # Evolve integer numerators of (K-p)^j acting on a charge-uniform vector.
    # In the computational basis every exchange bond exchanges equal-weight strings.
    h=4;u=int(p*h);assert F(u,h)==p
    counts=range(1<<n)
    weights=[u**i.bit_count()*(h-u)**(n-i.bit_count()) for i in counts]
    links=[[i^(3<<j) for j in range(n-1) if ((i>>j)^(i>>(j+1)))&1] for i in counts]
    powers=[[1]*(1<<n)]
    for k in range(n):
        x=powers[-1]
        powers.append([((h*(i&1)-u)+2*len(links[i]))*x[i]-2*sum(x[j] for j in links[i]) for i in counts])
    mu=[F(sum(w*a*b for w,a,b in zip(weights,powers[k//2],powers[k-k//2])),h**(n+k)) for k in range(2*n+1)]
    return [sum(comb(k,j)*mu[j]*mu[k-j] for j in range(k+1)) for k in range(2*n+1)]
@lru_cache(None)
def bound_exact(p,n):
    z=mu_two_copy(p,n)
    # ad^n(|v><v|)=V D V*, nonzero spectrum identical to D(V*V).
    DG=sp.Matrix([[(1 if k%2==0 else -1)*comb(n,k)*z[n-k+j] for j in range(n+1)] for k in range(n+1)])
    iv=DG.charpoly().as_poly().intervals(eps=sp.Rational(1,10**8))
    assert sum(m for _,m in iv)==n+1
    return sum(max(abs(F(a)),abs(F(b)))*m for (a,b),m in iv)/2
def main():
    for n in (2,4,6,8,10,12):
        d=sum(bound_exact(p,n) for p in (F(1,2),F(1,4)))
        print(n,float(d),float(d/factorial(n)*prod(F(2*j+1,4)**2 for j in range(n//2))),flush=True)
if __name__=='__main__':main()
