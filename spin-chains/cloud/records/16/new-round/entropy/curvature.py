"""An exact row bound on the square of a two-copy local double commutator."""
from fractions import Fraction as F
from math import isqrt
import numpy as np
from scipy.sparse import coo_matrix, diags, identity
from xxx_certificate import LOG2,log_bounds
def witness_curvature():
    n=1024
    t=np.arange(n);ident=identity(n,dtype=np.int64,format='csr')
    def swap(j,k):
        v=t ^ ((((t>>j)^(t>>k))&1)*((1<<j)|(1<<k)))
        return coo_matrix((np.ones(n,dtype=np.int64),(t,v)),shape=(n,n)).tocsr()
    H=sum(ident-swap(j,j+1) for j in (0,1,2,3,5,6,7,8))
    m=2*(ident-swap(2,7))
    z=diags(1-2*(((t>>2)^(t>>7))&1),dtype=np.int64).tocsr()
    def dd(O):
        a=H@O-O@H
        return H@a-a@H
    def rowmax(T):return int(abs(T).sum(axis=1).max())
    M,Z=dd(m),dd(z)
    gamma=tuple(-4*x/15 for x in reversed(log_bounds(F(1,31))))
    assert F(693,1000)<=LOG2[0]<=LOG2[1]<=F(694,1000)
    assert F(915,1000)<=gamma[0]<=gamma[1]<=F(916,1000)
    total=F(0)
    for T,err in ((-693*M-500*Z,rowmax(M)),(916*M+693*Z,rowmax(M)+rowmax(Z))):
        assert rowmax(T)**2 < 2**62
        sq=rowmax(T@T)
        root=isqrt(sq)
        total+=F(root+(root*root<sq)+err,4000)
    return total
if __name__=='__main__':print(witness_curvature())
