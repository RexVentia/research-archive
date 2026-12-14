"""Exact coupon-collector law for the whole explicit boundary-string tower.
Certified lower bounds on exponential exclusion rates via entropy tangents.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,prod
from mpmath import iv
iv.dps=50
def num(q):return iv.mpf(q.numerator)/q.denominator
def exact_draws(n,m):
    if m==0:return F(1)
    return sum((-1)**k*comb(m,k)*(1-F(2*k,2*m+1))**n for k in range(m+1))
def distribution(n,m,squared):
    hit=[F(1)]+[F(0)]*m
    for _ in range(n):
        after=[F(0)]*(m+1)
        for j,weight in enumerate(hit):
            remain=m-j
            fail=(1-F(2*remain,2*m+1))**(2 if squared else 1)
            after[j]+=weight*fail
            if j<m:after[j+1]+=weight*(1-fail)
        hit=after
    return hit[m]
def rate(q,xi):
    q=num(q);xi=num(xi)
    g=xi*iv.exp(-2/xi);slope=(1+2/xi)*iv.exp(-2/xi)
    return g-xi*slope-iv.log(1-q+q*iv.exp(-slope))
def run():
    for m in range(1,10):
        r=[F(2*j-1,2*m+1) for j in range(1,m+1)]
        assert prod((1+s)/(1-s) for s in r)==comb(2*m,m)
        for n in range(0,21):
            p=exact_draws(n,m);s=distribution(n,m,True)
            assert p==distribution(n,m,False)
            assert 0<=s<=exact_draws(2*n,m)
            # Direct coefficient of the geometric gap generating function (partial l1 mass).
            head=[F(1)]+[F(0)]*max(0,n-m)
            for rho in r:
                for k in range(1,len(head)):head[k]+=rho*head[k-1]
            pmass=sum(head)*prod(1-x for x in r) if n>=m else F(0)
            assert p==pmass
    from itertools import combinations
    for m in range(2,6):
        def rep_amp(x):
            return prod(F(2*j-1,2*m-1)**(y-(x[j-1]+1 if j else 0)) for j,y in enumerate(x))
        for positions in combinations(range(12),m):
            a=rep_amp(positions)
            K=a*(0 in positions)
            for j in range(m):
                for step in (-1,1):
                    nxt=positions[j]+step
                    if nxt<0 or nxt in positions:continue
                    ys=list(positions);ys[j]=nxt
                    K+=(a-rep_amp(ys))/2
            assert K==a*(1+F(1,2*m-1))
    terms=[(F(1,2),F(12,25)),(F(3,4),F(71,100)),(F(1,4),F(499,2000))]
    print('Exact gap laws, l1 norms and two-draw coupling verified for m=1,...,9; N=0,...,20.')
    for q,x in terms:
        value=rate(q,x)
        print(f'hole_fraction={q} tangent={x} lower_rate_interval={value}')
        assert value.a>iv.mpf({F(1,2):'0.00824',F(3,4):'0.04651',F(1,4):'0.00008'}[q])
if __name__=='__main__':run()
