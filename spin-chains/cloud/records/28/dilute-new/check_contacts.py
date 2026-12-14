"""Exact symbolic-contact identity at 2*H using Gaussian integers represented
by small complex integers inside binary64 (each arithmetic result <2^53)."""
from itertools import combinations
from math import prod
N=9
f=[complex((5*j+2)%7-3,(3*j+1)%5-2) for j in range(N)]
def imax(z):
    assert z.real==int(z.real) and z.imag==int(z.imag)
    assert max(abs(z.real),abs(z.imag))<2**45
def one(h,j):
    return int(j==0)*2*h*f[j]+sum(f[j]-f[k] for k in (j-1,j+1) if 0<=k<N)
checks=0
for h in (-1,1):
    for n in range(1,N+1):
        for xs in combinations(range(N),n):
            s=set(xs);v=prod(f[j] for j in s)
            hg=2*h*int(0 in s)*v
            dg=sum(one(h,j)*prod(f[i] for i in s-{j}) for j in s)
            source=0
            for j in range(N-1):
                if (j in s) != (j+1 in s):
                    hg+=v-prod(f[i] for i in s^{j,j+1})
                if j in s and j+1 in s:source+=(f[j+1]-f[j])**2*prod(f[i] for i in s-{j,j+1})
            for u in [hg,dg,source]: imax(u)
            assert dg-hg==-source
            checks+=1
print('Exact Gaussian-integer contact relations checked:',checks)
