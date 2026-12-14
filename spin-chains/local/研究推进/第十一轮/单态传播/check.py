"""Independent matrix and kernel checks. The asymptotic estimates are analytic."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.special import jv
from scipy.linalg import expm
from scipy.integrate import quad
from pathlib import Path
import json
rng=np.random.default_rng(1112)
def pick(x,n,j):
    a=x.reshape(2**j,2,2,-1)
    return ((a[:,0,1,:]-a[:,1,0,:])/np.sqrt(2)).ravel()
def h(x,n,j):
    a=x.reshape([2]*n)
    return ((a-a.swapaxes(j,j+1))/2).ravel()
def end(x):
    y=x.copy()
    y[:len(x)//2]=0
    return y
def K(x,n):return sum((h(x,n,j) for j in range(n-1)),end(x))
def norm2(x):return np.vdot(x,x).real
def run(n):
    x=rng.normal(size=2**n)+1j*rng.normal(size=2**n)
    x/=np.linalg.norm(x)
    y=K(x,n)
    w=x[len(x)//2:]; u,v=np.split(w,2)
    g=[pick(x,n,j) for j in range(n-1)]
    r=n-2
    err=[abs(np.vdot(x,y)-norm2(w)-sum(map(norm2,g))),
         np.linalg.norm(y[len(y)//2:]-(w+K(w,n-1)-end(w)-np.r_[g[0],g[0]*0]/np.sqrt(2))),
         np.linalg.norm(np.split(y,4)[2]-(u+K(u,r)-g[0]/np.sqrt(2)-np.r_[u[:len(u)//2]*0,(np.split(u,2)[1]+np.split(v,2)[0])/2]))]
    for j in range(n-1):
        z=K(g[j],r)+g[j]
        if j:z-=g[j-1]/2
        if j+1<len(g):z-=g[j+1]/2
        if j==0:z-=end(g[j])+u/np.sqrt(2)
        elif j+1<len(g):
            z-=h(g[j],r,j-1)
            # Inner and outer singlets contracted directly on four original spins.
            a=x.reshape(2**(j-1),2,2,2,2,-1)
            pair=(a[:,0,0,1,1]-a[:,0,1,0,1]-a[:,1,0,1,0]+a[:,1,1,0,0])/2
            err.append(abs(norm2(pair)-norm2(h(g[j],r,j-1))))
        # Rightmost cut has no missing bulk link.
        err.append(np.linalg.norm(z-pick(y,n,j)))
    return float(max(err))
def kernels():
    worst=0.
    for kind in ['odd','even']:
        d=np.eye(48)-.5*(np.eye(48,k=1)+np.eye(48,k=-1))
        if kind=='even':d[0,1]=d[1,0]=-1/np.sqrt(2)
        for t in [.05,.7,3.1,7.4]:
            mat=expm(-1j*t*d)
            A=lambda l:np.exp(-1j*t)*1j**l*jv(l,t)
            for n in range(1,10):
                for m in range(10):
                    y=A(n-m)-A(n+m+2) if kind=='odd' else ((A(n-m)+A(n+m)) if m else np.sqrt(2)*A(n))
                    worst=max(worst,abs(mat[n,m]-y))
    return float(worst)
errs=[run(n) for n in range(4,11) for _ in range(5)]
ke=kernels()
assert max(errs+[ke])<5e-13
windows={}
for j in [6,18,50,100,200]:
    k=j+.5
    val,err=quad(lambda x:.5*jv(j+1,x)**2,(k/2.05)**2,(k/1.85)**2,epsabs=2e-12,limit=4096)
    assert err<1e-8
    windows[j]=round(val,10)
out=dict(seed=1112,states=len(errs),operator_residual_below_5e_13=True,
         kernel_residual_below_5e_13=True,free_windows=windows,
         free_limit=round(float(np.log(2.05/1.85)/np.pi),10))
print(out)
Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
