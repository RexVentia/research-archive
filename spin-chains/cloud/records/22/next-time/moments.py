from math import comb, isqrt
from fractions import Fraction as Q
import numpy as np

def root_up(x):
    return Q(isqrt(x.numerator*10**20//x.denominator)+1,10**10)

def moments(num,n):
    ix=np.arange(1<<n)
    v=[np.ones(1<<n,dtype=object)]
    mult=(4*(ix&1)-num).astype(object)
    pairs=[ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    for _ in range(n):
        base=v[-1]
        V=mult*base
        for pair in pairs:
            V+=2*(base-base[pair])
        v.append(V)
    w=np.array([num**i.bit_count()*(4-num)**(n-i.bit_count()) for i in range(1<<n)],dtype=object)
    return [Q(int(w@(v[k//2]*v[k-k//2])),4**(n+k)) for k in range(2*n+1)]

def deriv(num,n):
    mu=moments(num,n)
    nu=[sum(comb(k,j)*mu[j]*mu[k-j] for j in range(k+1)) for k in range(2*n+1)]
    return tuple(sum(Q(comb(n,j),2)*root_up(m[2*j]*m[2*(n-j)]) for j in range(n+1)) for m in (mu,nu))
if __name__=='__main__':
    from math import factorial,prod
    for n in (2,4,6,8,10,12):
        rem=prod((i+.5)*.5 for i in range(n//2))**2/factorial(n)
        for p in (2,1):
            print(n,p,[round(rem*float(x),9) for x in deriv(p,n)])
