"""Small independent matrix tests for the neutral reference estimate."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
import json

def test(N):
    I=np.eye(2);Z=np.diag([1.,-1.]);S=np.array([[0.,1.],[0.,0.]])
    def local(op,j):return np.kron(np.kron(np.eye(2**j),op),np.eye(2**(N-1-j)))
    sp=[local(S,j) for j in range(N)]
    zz=[local(Z,j) for j in range(N)]
    one=np.eye(2**N)
    Q=sum((.5*one+sum(zz[:j]))@sp[j] for j in range(N))
    def comm(a,b):return a@b-b@a
    d=1;r=N//2
    ratios=[]
    T=0
    for j in range(r,2*r):
        t=sp[d]@sp[j].T
        assert np.max(abs(comm(sum(zz),t)))<1e-13
        ratios.extend(np.linalg.norm(comm(x,t),2)/(3*j+1) for x in (Q,Q.T))
        T+=t/r
    assert max(ratios)<1
    # Build exchange projectors from swapped computational-basis labels.
    K=(one-zz[0])/2
    labels=np.arange(2**N)
    for j in range(N-1):
        fl=((labels>>j)^(labels>>(j+1)))&1
        K+=(one-one[labels^(fl*(3<<j))])/2
    p=.25;a=np.sqrt([1-p,p]);u=np.sqrt(p*(1-p))
    omega=np.array([1.])
    for _ in range(N):omega=np.kron(omega,a)
    D=sum(j*j*local(I-np.outer(a,a),j) for j in range(N))
    vals,vec=eigh(K)
    data=[]
    for time in (.1,.5,1.,2.,5.,10.):
        psi=vec@(np.exp(-1j*time*vals)*(vec.T@omega))
        M=np.vdot(psi,D@psi).real
        assert M<=np.sqrt(p)*time+2.5*p*time**2+1e-12
        err=abs(np.vdot(psi,(T-u*sp[d])@psi))
        cap=2*(1+u)*np.sqrt(max(0,M)/r**3)
        assert err<=cap+1e-12
        data.append(dict(t=time,M=M,error=err,cap=cap))
    return dict(N=N,max_comm_ratio=max(ratios),data=data)
if __name__=='__main__':
    assert __debug__
    out=[test(n) for n in (4,6,8)]
    Path(__file__).with_name('reference_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print('checks passed',max(v['max_comm_ratio'] for v in out))
