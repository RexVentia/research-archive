"""Independent exact-rational checks of boundary current, eigenstates and form factors."""
from fractions import Fraction as F
from itertools import combinations
from math import prod, comb
import numpy as np
import sympy as sp

def generators(n):
    inds=np.arange(1<<n,dtype=np.int64)
    eye=np.eye(len(inds),dtype=np.int64)
    f2=np.diag(2*(inds&1))
    h2=[eye-eye[inds^((((inds>>j)^(inds>>(j+1)))&1)*(3<<j))] for j in range(n-1)]
    n1=np.diag((inds>>1)&1)
    return eye,f2,h2,n1

def brackets(x,y):return x@y-y@x
def current_test():
    # H2=2K, h2=2h, current J=i*sum[H2_j,H2_{j+1}]/4.
    for n in range(2,8):
        eye,f2,h2,n1=generators(n)
        for field in (0,1):
            a=[field*f2]+h2
            comm=sum(brackets(x,y) for x,y in zip(a,a[1:]))
            rhs=4*f2@(eye-n1)-2*(h2[0]+h2[-1]) if field else 2*(h2[0]-h2[-1])
            assert np.array_equal(-brackets(sum(a),comm),rhs)
def amp(x):
    m=len(x)
    return prod(F(2*j+1,2*m+1)**(y-(x[j-1]+1 if j else 0)) for j,y in enumerate(x))
def local_defect_square():
    eye,f2,h2,n1=generators(2)
    d8=-6*(f2+h2[0])+6*f2@h2[0]@f2
    assert np.array_equal(d8@d8,36*(f2+2*n1))
def eigen_tests():
    for m in range(1,7):
        for x in combinations(range(13),m):
            val=amp(x)*(0 not in x)
            for i in range(m):
                for step in (-1,1):
                    v=x[i]+step
                    if v<0 or v in x: continue
                    y=list(x);y[i]=v
                    val+=(amp(x)-amp(y))/2
            assert val==F(1,2*m+1)*amp(x)
def form_factors():
    for d in range(0,75):
        # For j>d, the ratio of successive terms in F12 is 1/5;
        # for the diagonal two-hole probability the ratio is 9/25.
        left=sum(amp((j,))*amp((j,d)) for j in range(d))
        right=amp((d+1,))*amp((d,d+1))*F(5,4)
        form=F(15,8)*F(3,5)**d-F(35,24)*F(1,15)**d
        assert form==left+right and form>0
        prob=sum(amp((j,d))**2 for j in range(d))+amp((d,d+1))**2*F(25,16)
        assert prob==F(25,8)*F(9,25)**d-F(25,16)*F(1,25)**d
    assert F(1)+F(1,5)-2*F(1,3)==F(8,15)
def entropy_test():
    x,u,v,s,t=sp.symbols('x u v s t')
    num=(1-s*x)*(1-(t+v)*x)-(1-t*x)*(1-(s+u)*x)
    w0=u-v;w1=u*(1-t)-v*(1-s)
    assert sp.expand(num-x*((1-x)*w0+x*w1))==0
    assert F(8,9)*F(15,8)**2/F(25,8)==1
if __name__=='__main__':
    local_defect_square()
    current_test();print('Both boundary-current commutators agree exactly on lengths 2 through 7.')
    eigen_tests();print('Exact half-line coordinate equation passed for m=1,...,6, all coordinates <13, including exterior hops.')
    form_factors();print('Both closed form factors passed for d=0,...,74 with infinite tails summed exactly.')
    entropy_test();print('Entropy kernel and tail coefficient passed symbolic rational checks.')
