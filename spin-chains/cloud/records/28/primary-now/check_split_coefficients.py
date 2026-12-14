"""Exact, independent finite-matrix check of both leading sweep coefficients."""
from itertools import product
from math import comb
import numpy as np

def verify(n):
    ix=np.arange(1<<n)
    I=np.eye(len(ix),dtype=np.int64)
    A=[np.diag(2*(ix&1))]
    for j in range(n-1):
        flip=(((ix>>j)^(ix>>(j+1)))&1)*(3<<j)
        A.append(I-I[ix^flip])
    comm=lambda a,b:a@b-b@a
    K=sum(A);C=np.zeros_like(K)
    for j in range(n-1):
        a,b=A[j:j+2];z=A[j+2] if j+2<n else 0*b
        C+=-comm(a,comm(a,b))+2*comm(b+z,comm(b,a))
    dS=[I]+[np.zeros_like(I) for _ in range(4)]
    for a in A+A[::-1]:
        old=dS
        dS=[old[k]+sum(comb(k,l)*2**(l-1)*(old[k-l]@a)
                        for l in range(1,k+1)) for k in range(5)]
    def derivative(k):
        return sum(comb(k,r)*(-1)**(k-r)*(dS[r+1]@dS[k-r]) for r in range(k+1))
    assert np.array_equal(derivative(0),2*K)
    assert not derivative(1).any()
    assert np.array_equal(derivative(2),2*C)
    assert np.array_equal(derivative(3),2*comm(2*K,C))
    # int64 intermediates are safe for n<=6 via the induced infinity norm.
    assert (8*n)**4*8<2**62
for n in range(2,7):
    verify(n)
print("Direct gate-polynomial expansion verified at N=2,3,4,5,6.")
