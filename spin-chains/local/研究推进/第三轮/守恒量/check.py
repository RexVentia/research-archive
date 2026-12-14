"""Integer transfer commutator and independent vacuum-column checks."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from probe import np,I,Z,P,product

def embed(M,d,n):
    return np.kron(np.kron(np.eye(2**d),M),np.eye(2**(n-d-int(np.log2(len(M))))))

def test(n,u):
    h=embed(I-Z,0,n)
    for j in range(n-1):h+=embed(np.eye(4)-P,j,n)
    # Outer auxiliary at left. Swap it with each site by axis permutation.
    x=embed(I+2*u*Z,0,n+1)
    for j in range(1,n+1):
        perm=np.arange(2**(n+1)).reshape([2]*(n+1)).swapaxes(0,j).ravel()
        x=u*x+x[perm,:]
        x=u*x+x[:,perm]
    assert np.max(np.abs(x))*len(h)*20<2**52
    y=x.reshape(2,len(h),2,len(h))
    T=np.einsum('aiaj->ij',y)
    assert np.array_equal(T@h,h@T)
    for p in (.25,.5):
        a=product(p);b=a[::-1]*[1,-1]
        def vec(d):
            v=np.array([1.])
            for j in range(n):v=np.kron(v,b if j==d else a)
            return v
        k=(I+2*u*Z)/(1+2*u)
        A=np.einsum('a,aibj,b->ij',a,y,a)/((1+u)**(2*n)*(1+2*u))
        z=(a@k@a)*vec(-1)+sum((b@k@a)*(u/(1+u))**d/(1+u)*vec(d) for d in range(n))
        assert np.linalg.norm(A@vec(-1)-z)<1e-12

if __name__=='__main__':
    for n in range(1,8):
        for u in (1,2,3,4):test(n,u)
    print('28 commutators and 56 vacuum columns passed')
