"""Verify the interior common-kernel obstruction, and short-time Gram minors,
using only integer arithmetic on finite computational configurations.
"""
from math import factorial
import numpy as np
from fractions import Fraction as F

def swap(g,j):
    return g ^ (((g>>j ^ g>>(j+1))&1)*(3<<j))

def left_step(f, d):
    # Take a=(3,4)/5 and its real orthogonal vector, order a=0,b=1.
    # 50 H includes 2x2 boundary field [[32,24],[24,18]], contact 25*n^b.
    ix=np.arange(1<<d)
    ans=(32-14*(ix&1)+25*((ix>>(d-1))&1))*f+24*f[ix^1]
    for j in range(d-1):
        ans+=25*(f-f[swap(ix,j)])
    return ans

def check_left(d):
    n=1<<d
    for k in range(d):
        # All configurations with right k spins already in a.
        for x in range(1<<(d-k)):
            f=np.zeros(n,dtype=object)
            f[x]=1
            for _ in range(k):
                f=left_step(f,d)
            end=f[n//2:]
            exp=np.zeros(n//2,dtype=object)
            src=1<<(d-1-k)
            if x&src:
                exp[x^src]=(-25)**k
            assert np.array_equal(end,exp)
    f=np.zeros(n,dtype=object)
    f[0]=1
    for _ in range(d):
        f=left_step(f,d)
    exp=np.zeros(n//2,dtype=object)
    exp[0]=24*(-25)**(d-1)
    assert np.array_equal(f[n//2:],exp)

def check_short_time(p,d):
    # After removing the initial energy and extracting g**number from
    # each amplitude, g**2=p(1-p) is rational, even at p=1/4.
    v=p*(1-p)
    n=d+3
    ix=np.arange(1<<n)
    f=np.zeros(1<<n,dtype=object);f[0]=F(1)
    scale=[p.denominator**2*2]
    # Matrices act on sector-rescaled coefficients of exp((-it)K).
    I=scale[0]
    def step(f):
        h=f.copy()*0
        for j in range(n-1):
            h+=(I//2)*(f-f[swap(ix,j)])
        # f basis factor g^n: from fewer to n after creation coefficient 1.
        h+=np.array([I if j&1 else int(I*v) for j in ix],dtype=object)*f[ix^1]
        h+=int(I*(1-2*p))*(ix&1)*f
        return h
    amps=[f]
    for _ in range(d+2):
        f=step(f)
        amps.append(f)
    def val(k,x):
        return F(amps[k][x],I**k*factorial(k))
    for k in range(d+3):
        m=sum(val(l,0)*val(k-l,1|(1<<d))-val(l,1)*val(k-l,1<<d) for l in range(k+1))
        want= -2*F((-1)**d,2**d*factorial(d+2)) if k==d+2 else F(0)
        assert m==want,(p,d,k,m,want)
if __name__=='__main__':
    for d in range(1,9):
        check_left(d)
    for p in (F(1,2),F(1,4)):
        for d in range(1,8):
            check_short_time(p,d)
    print("All finite left shortest paths checked for d=1,...,8.")
    print("Leading exterior minors checked for the two original tilts, d=1,...,7.")
