from fractions import Fraction as F
from math import comb
from functools import cache
@cache
def raw(a,n=12):
    # 4(K-p), 4p=a
    v=[[1]*(1<<n)]
    links=[[x^(3<<j) for j in range(n-1) if ((x>>j)^(x>>(j+1)))&1] for x in range(1<<n)]
    for _ in range(n):
        r=v[-1]
        v.append([((x&1)*4-a+2*len(q))*r[x]-2*sum(r[y] for y in q) for x,q in enumerate(links)])
    weights=[a**x.bit_count()*(4-a)**(n-x.bit_count()) for x in range(1<<n)]
    m=[F(sum(w*r*s for w,r,s in zip(weights,v[j//2],v[(j+1)//2])),4**(n+j)) for j in range(2*n+1)]
    def twice(m):return [sum(comb(j,k)*m[k]*m[j-k] for k in range(j+1)) for j in range(2*n+1)]
    return twice(m),twice(twice(m))
