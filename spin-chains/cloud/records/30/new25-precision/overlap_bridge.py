"""Global fidelity overlap between two right-isometric checkpoint proposals.

The archival template is new-prefix/regenerate/bridge.py. A matrix-level check
uses extended precision with a roundoff bound for polar normalization detailed
in spatial-proof.md; below we retain the archival 9.2e−8 overlap inflation.
"""
from pathlib import Path
import numpy as np,sys
from fractions import Fraction as F
here=Path(__file__).resolve().parent;sys.path.insert(0,str(here.parent/'work24'))
from latecheck import bell_sites
def compare(left,right):
    z=np.clongdouble;assert np.finfo(np.longdouble).eps<=2**-63
    a,b=np.load(left),np.load(right)
    assert len(a.files)==len(b.files)==114
    X=np.ones((1,1),dtype=z);na=nb=0
    for j in range(113,-1,-1):
        A=a[f'arr_{j}'].astype(z);B=b[f'arr_{j}'].astype(z)
        sd=114
        assert max(A.shape+B.shape)<=120
        if j:
            for U in (A,B):
                V=U.reshape(U.shape[0],-1)
                assert np.linalg.norm(V@V.conj().T-np.eye(V.shape[0]))<1.2e-12
        else:
            na=np.vdot(A,A).real;nb=np.vdot(B,B).real
            assert .99<na<1.01 and .99<nb<1.01
        assert np.linalg.norm(X)<1.02*np.sqrt(min(X.shape))
        X=sum(A[:,s,:]@X@B[:,s,:].conj().T for s in (0,1))
    # 114 row polar corrections, each <2e−12. Cross operators contract in
    # operator norm. Double complex GEMM errors bounded by 4γ_960, norms of
    # X_F,A_F,B_F below 12. Each sub-product per spin contributes <6.1e−14
    # after bounding exact remaining A_s,B_s operator norms by 1+2e−12.
    # At most ~4.9e−10 total including the two chains' polar corrections.
    f=F(str(abs(X[0,0])/np.sqrt(na*nb)))-F(6,10**10)
    return bell_sites.c.sqrtb(1-f*f)[1]
if __name__=='__main__':
    print(float(compare(*sys.argv[1:])),flush=True)
