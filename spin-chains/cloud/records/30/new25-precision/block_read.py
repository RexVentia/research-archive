"""Re-read the three-site density from binary64 checkpoints in extended precision.

High-precision transfer avoids the square root of a density matrix. The proof
in spatial-proof.md gives the error per displayed real or imaginary component.
"""
from pathlib import Path
import numpy as np,json,sys
here=Path(__file__).resolve().parent
def read(p,start=25,n=3,t=120,src=None):
    source=src or here.parent/'work24'/f'checkpoint_{p}_{t}.npz'
    Z=np.clongdouble
    assert np.finfo(np.longdouble).eps<=2**-63
    dat=np.load(source)
    A=[dat[f'arr_{j}'].astype(Z) for j in range(start+n)]
    assert max(max(x.shape[0],x.shape[-1]) for x in A)<=120
    assert 0.99<np.linalg.norm(A[0].ravel())<1.01
    maxdef=0
    for a in A[1:]:
        w=a.reshape(a.shape[0],-1)
        assert np.linalg.norm(w.ravel())<11
        miss=w@w.conj().T-np.eye(w.shape[0])
        maxdef=max(maxdef,float(np.linalg.norm(miss.ravel())))
    assert maxdef<1.1e-12
    print('p, checked row isometries, max read defect',p,len(A)-1,maxdef,flush=True)
    E=np.ones((1,1),dtype=Z)
    for a in A[:start]:
        u,v=a[:,0,:],a[:,1,:]
        E=u.conj().T@(E@u)+v.conj().T@(E@v)
        assert .99<E.trace().real<1.01 and np.linalg.norm(E.ravel())<1.01
    x=[np.eye(A[start].shape[0],dtype=Z)]
    for a in A[start:]:
        x=[v@a[:,s,:] for v in x for s in (0,1)]
        assert max(np.linalg.norm(v.ravel()) for v in x)<12
    R=np.array([[np.vdot(y,E@v) for y in x] for v in x]);assert .98<R.trace().real<1.02;R/=R.trace()
    assert np.max(abs(R-R.conj().T))<1e-14
    return {'re':np.rint(R.real*10**13).astype('int64').tolist(),'im':np.rint(R.imag*10**13).astype('int64').tolist()}
if __name__=='__main__':
    print('Reading...')
    (here/'block_rho.json').write_text(json.dumps([read(2),read(1)])+'\n')
