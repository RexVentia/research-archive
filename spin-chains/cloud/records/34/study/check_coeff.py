"""Independent coefficient reconstruction using direct matrix products of projection gates.
No Pauli commutator recurrence is used for the reference coefficients.
"""
from math import factorial, lcm
from fractions import Fraction as F
from pathlib import Path
from lie_coeff import anchor, bound
from check_algebra import generators
import numpy as np
def verify(n,kmax=7):
    identity,f,h,_=generators(n)
    a=[f]+h
    hgen=sum(a)
    # Expand in real formal variable z = -iv. All coefficients kept as
    # 2^(m+1) m! [z^m] S. Directly exp(zP/2)=I+(exp(z/2)-1)P.
    zero=lambda:np.zeros_like(identity,dtype=object)
    S=[identity.astype(object)]+[zero() for _ in range(kmax+1)]
    # Instead use normalized matrix Taylor derivatives 4^m m! [z^m] S,
    # for which the single gate at order r>0 equals 2^(r-1) (2P).
    from math import comb
    for P2 in a+list(reversed(a)):
        prev=S;S=[x.copy() for x in prev]
        for m in range(1,kmax+2):
            for r in range(1,m+1):
                S[m]+=comb(m,r)*2**(r-1)*(prev[m-r]@P2)
    # In this formal variable B=S' S^{-1}; B S=S'. The normalized
    # coefficients 4^(m+1) m! [z^m]B obey the following recursion.
    B=[]
    for m in range(kmax+1):
        val=S[m+1].copy()
        for j in range(m):
            val-=comb(m,j)*(B[j]@S[m-j])
        B.append(val)
    assert np.array_equal(B[0],2*hgen)
    for k in range(2,kmax+1):
        terms={}
        for j in range(n):
            for key,v in anchor(n,j,k).items():terms[key]=terms.get(key,0)+v
        mat=zero()
        for s in range(len(mat)):
            for (x,z),v in terms.items():
                mat[s^x,s]+=v*(-1)**((s&z).bit_count()%2)
        assert np.array_equal(mat,2**(k+1)*B[k]),(n,k)
if __name__=='__main__':
    for n in (2,3,4,5):verify(n)
    upper=[F(2464,1000),F(46,1000),F(520,1000),F(14,1000)]
    for k,v in enumerate(upper,4):assert bound(114,k)<v
    print('Direct matrix power series agrees exactly at lengths 2,3,4,5 and degrees 2 through 7.')
    print('All four 114-site coefficient bounds are certified by integer matrix arithmetic.')
