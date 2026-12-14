"""Independent exact series test (powers to degree four) in short finite chains."""
from math import comb
import numpy as np
from split_sharp import bulk,F
from charge import matrices

def run(n):
    h,q,d=matrices(n);dim=2**n;ids=np.arange(dim);eye=np.eye(dim,dtype=np.int64)
    e=[np.diag(2*(ids&1))]+[eye-eye[ids^((((ids>>j)^(ids>>(j+1)))&1)*(3<<j))] for j in range(n-1)]
    U=[eye.copy()]+[0*eye for j in range(4)]
    for L in e+list(reversed(e)):
        U=[v+sum((comb(k,j)*2**(j-1))*(U[k-j]@L) for j in range(1,k+1)) for k,v in enumerate(U)]
    D=[sum(comb(k,j)*(-1)**(k-j)*U[j+1]@U[k-j] for j in range(k+1)) for k in range(4)]
    assert np.array_equal(D[0],2*h) and not D[1].any()
    assert np.array_equal(D[2],2*(q+d)) or np.array_equal(D[2],-2*(q+d))
    assert np.array_equal(D[3],2*(h@D[2]-D[2]@h));assert np.array_equal(h@q,q@h)
    print('exact formal jet through cubic, N=',n)
if __name__=='__main__':
    for n in range(2,8):run(n)
    print('rational per-anchor majorants',*[str(b) for b in bulk(7)[4:]])
