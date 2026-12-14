from fractions import Fraction as F
from functools import lru_cache
from math import factorial,comb
from energy import sqceil
import numpy as np
@lru_cache(maxsize=None)
def derivative(p,m,copies):
    n=m;ix=np.arange(1<<n);den=p.denominator;num=p.numerator
    perms=[ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    weights=np.array([num**int(x).bit_count()*(den-num)**(n-int(x).bit_count()) for x in ix],dtype=object)
    cols=[np.ones(len(ix),dtype=object)]
    for k in range(m):
        v=cols[-1];h=(2*den*(ix&1)-2*num)*v
        for pm in perms:h=h+den*(v-v[pm])
        cols.append(h)
    mu=[]
    for k in range(2*m+1):
        i=k//2;j=k-i
        mu.append(F(int(weights@(cols[i]*cols[j])),den**n*(2*den)**k))
    if copies==2:mu=[sum(comb(j,k)*mu[k]*mu[j-k] for k in range(j+1)) for j in range(2*m+1)]
    crude=sum(comb(m,k)*sqceil(mu[2*k])*sqceil(mu[2*(m-k)]) for k in range(m+1))/2
    hs=sum((-1)**k*comb(2*m,k)*mu[k]*mu[2*m-k] for k in range(2*m+1))
    weak=min(crude,sqceil((m+1)*hs)/2)
    if m%2:return weak
    import sympy as sp
    gram=sp.Matrix([[sp.Rational(mu[i+j].numerator,mu[i+j].denominator) for j in range(m+1)] for i in range(m+1)])
    sign=sp.zeros(m+1)
    for i in range(m+1):sign[i,m-i]=(-1)**i*comb(m,i)
    cp=(sign*gram).charpoly().as_poly()
    intervals=cp.intervals(eps=sp.Rational(1,10**12))
    assert sum(count for _,count in intervals)==m+1
    tr=sum(max(abs(left),abs(right))*e for (left,right),e in intervals)
    return min(weak,F(int(tr.p),int(tr.q))/2)
if __name__=='__main__':
    for m in [4,6,8,10]:
        for p in (F(1,2),F(1,4)):
            prod=F(1)
            for j in range(m):prod*=abs(F(1,4)-(j+1-m//2)*F(1,2))
            print(m,p,*(float(prod*derivative(p,m,c)/factorial(m)) for c in [1,2]))
