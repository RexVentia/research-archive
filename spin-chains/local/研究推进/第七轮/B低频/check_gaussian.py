"""Independent finite-matrix checks for the half-line anti-concentration proof.
The finite characteristic function is compared with its *truncated* independent-spin analogue.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, math, json
from pathlib import Path

def check(n,u):
    dim=1<<n
    s=math.sqrt(1+2*u)
    z,q=1/(1+u),u/(1+u)
    ids=np.arange(dim)
    # VJ built by its action on all columns in the a,b basis, auxiliary is high bit.
    V=np.vstack((np.eye(dim),np.zeros((dim,dim))))
    k=np.arange(2*dim)
    for j in reversed(range(n)):
        x=((k>>n)^(k>>j))&1
        V=q*V+z*V[k^(x<<n)^(x<<j)]
    W,T=V[:dim],V[dim:]
    A=V.T@(z*V+2*(1-z)*np.vstack((T,W)))/(2-z)
    C=np.zeros((dim,dim))
    w=[]
    for j in range(n):
        keep=ids[(ids>>j)&1==1]
        C[keep^(1<<j),keep]=z*q**j
        w.append(s*z*q**j)
    H=s*(C+C.T)
    col=np.zeros(dim)
    col[0]=s**(-2)
    col[1<<np.arange(n)]=(1-s**(-2))*np.array(w)/s
    err=float(np.max(abs(A[:,0]-col)))
    assert err<1e-12
    ratios=[]
    for r in range(min(4,n)+1):
        idx=[k for k in ids if int(k).bit_count()<=r]
        for F,b in [(T,math.sqrt(r*z)),(W-np.eye(dim),2*math.sqrt(r*z)),(T-C,math.sqrt(2*r*(r-1))*z),(s*A-H,18*(r+1)/s)]:
            lhs=np.linalg.norm(F[:,idx],2)
            assert lhs<=b+1e-11
            ratios.append(float(lhs/b) if b else 0.)
    lam,Q=np.linalg.eigh(s*A)
    phi=[]
    for t in (.01,.2,.5,1.,2.):
        c=Q[0]**2@np.exp(1j*t*lam)
        h=np.cos(t*np.array(w)).prod()
        ratio=abs(c-h)/(32/s*(t+t**3/2))
        assert ratio<=1+1e-11
        phi.append(float(ratio))
    return dict(n=n,u=u,first_column_error=err,max_norm_ratio=max(ratios),max_characteristic_ratio=max(phi),retained_weight_sq=float(np.dot(w,w)))

if __name__=="__main__":
    data=[check(n,u) for n in (3,5,7,8) for u in (.2,.5,1.,2.,8.,32.)]
    out=dict(cases=len(data),max_first_column_error=max(q['first_column_error'] for q in data),max_norm_ratio=max(q['max_norm_ratio'] for q in data),max_characteristic_ratio=max(q['max_characteristic_ratio'] for q in data))
    print(out)
    Path(__file__).with_name('gaussian_checks.json').write_text(json.dumps(dict(summary=out,cases=data),indent=2)+'\n')

