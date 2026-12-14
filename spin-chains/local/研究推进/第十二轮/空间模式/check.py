"""Exact local operator identity, and a finite open-chain time-mode comparison."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2')
import numpy as np
import scipy.linalg as la
from pathlib import Path
import json
def exact():
    n=7
    ids=np.arange(2**n)
    eye=np.eye(len(ids),dtype='int64')
    def x(j):return eye[ids^(1<<j)]
    def h(i,j):
        mask=((ids>>i)^(ids>>j))&1
        return eye-eye[ids^(mask*((1<<i)+(1<<j)))]
    # Operators stored with H,L,h multiplied by two. F = i*F0.
    H=2*np.diag(ids&1)+sum(h(i,i+1) for i in range(n-1))
    def F(i,j):return (x(i)-x(j))@(eye-h(i,j))
    # Determine sign by the physical definition F=YZ-ZY.
    # <11|F|00>=0 and <01|F|00>=i for i=0,j=1 under little endian.
    assert F(0,1)[1,0]==1
    f=[0,0,4,-2,3,1,0]
    L=[2*np.diag(ids&1)+sum(h(i,i+1) for i in range(j-1)) for j in range(n)]
    O=sum(f[j]*L[j]@x(j) for j in range(n))
    lhs=2*(H@O-O@H)
    rhs=-sum(f[j+2]*(F(j,j+1)+F(j+1,j+2)-F(j,j+2)) for j in range(n-2))
    rhs+=2*sum((f[j]-f[j+1])*L[j]@F(j,j+1) for j in range(n-1))
    assert not np.any(lhs-rhs)
def diagonal(n):
    # Here site zero is the most significant bit.
    a=np.arange(2**n)
    count=np.array([int(i).bit_count() for i in a])
    out=[]
    for m in range(n+1):
        ix=a[count==m]
        b=np.arange(len(ix))
        H=np.diag((ix>>(n-1)).astype(float))
        for j in range(n-1):
            select=((ix>>j)^(ix>>(j+1)))&1
            dest=np.searchsorted(ix,ix^(select*(3<<j)))
            H[b,b]+=.5
            H[b,dest]-=.5
        E,U=la.eigh(H,overwrite_a=True,check_finite=False)
        out.append((ix,E,U))
    return out
def states(n,diag,t):
    y=np.empty((2**n,len(t)),complex)
    for ix,E,U in diag:
        y[ix]=U@((U.sum(0)*2**(-n/2))[:,None]*np.exp(-1j*E[:,None]*t))
    assert np.max(abs((abs(y)**2).sum(0)-1))<1e-10
    return y
def rotate(y,diag,t):
    # Record in the squeezed chain eigenbasis. The final time-independent
    # unitary would act on all vectors alike and cancels in every inner product.
    z=np.empty_like(y)
    for ix,E,U in diag:z[ix]=(U.T@y[ix])*np.exp(1j*E[:,None]*t)
    return z
def read(n,j,l,psi,D,t,w,T):
    p=np.moveaxis(psi.reshape([2]*n+[len(t)]),(j,j+l),(0,1)).reshape(4,-1,len(t))
    # In the lab basis, X singlet = (10-01)/sqrt2 and X triplet0 = (00-11)/sqrt2.
    u=rotate((p[2]-p[1])/(np.sqrt(2)*l),D,t)
    v=rotate(p[0]-p[3],D,t)
    flux=2*np.real((p[2]-p[1]).conj()*(1j*(p[0]-p[3]))).sum(0)/l
    assert max(abs(flux+np.sqrt(8)*np.imag((u.conj()*v).sum(0))))<1e-10
    e=float(w@(abs(u)**2).sum(0))
    J=float(w@flux)
    modes=np.arange(-1,2)
    test=np.exp(-2j*np.pi*t[:,None]*modes/T)*w[:,None]/np.sqrt(T)
    A=u@test;B=v@test
    er=(abs(A)**2).sum(0);jr=-np.sqrt(8)*np.imag((A.conj()*B).sum(0))
    assert er.sum()<=e+1e-10
    return np.array([e,er[1],er.sum()-er[1],e-er.sum(),J,jr[1],jr.sum()-jr[1],J-jr.sum()])
def main():
    exact()
    out=[]
    for n in (11,13):
        D=diagonal(n-2);full=diagonal(n)
        for j in (3,4,5,6):
            k=j+.5
            lo=(k/2.05)**2
            T=(k/1.85)**2-lo
            result=[]
            for nodes in (28,48):
                x,w=np.polynomial.legendre.leggauss(nodes)
                t=lo+T*(x+1)/2
                y=states(n,full,t)
                result.append(np.array([read(n,j,l,y,D,t,w*T/2,T) for l in (1,2,3)]))
            assert np.max(abs(result[0]-result[1]))<1e-10
            for l,row in enumerate(result[-1],1):
                vals=dict(zip('energy dc first_pair higher flux dc_flux first_pair_flux higher_flux'.split(),map(lambda x:round(float(x),11),row)))
                out.append(dict(n=n,j=j,span=l,**vals))
    path=Path(__file__).with_name('checks.json')
    path.write_text(json.dumps(dict(exact_identity=True,quadrature_nodes=[28,48],rows=out),indent=2)+'\n',encoding='utf8')
    print('PASS',len(out))
if __name__=='__main__':main()
