"""MPS proposal + local residual verifier; hashes and interval replay are separate."""
import sys, csv, time
import numpy as np
from scipy.linalg import svd
from fractions import Fraction as F
from math import factorial, sqrt, ceil, isqrt
from pathlib import Path
pnum, n, s, rank, last = map(int,sys.argv[1:])
first=100
assert 94<=last<100 and n==114 and s%8==0 and rank<=80
p=pnum/4
root=Path(__file__).resolve().parent
out=root/f'back_{pnum}_{n}_{s}_{rank}.csv'
sites=(28,)
dt=-F(1,2*s)
ex=sum((complex(float((-1)**(j//2)*dt**j/factorial(j)),0) if j%2==0 else complex(0,-float((-1)**(j//2)*dt**j/factorial(j)))) for j in range(14))
g0,g1=(1+ex)/2,(1-ex)/2
import os
base=Path(os.environ.get('XXX_BASE',root.parent/'large'))
saved=np.load(base/'input/prior/new-prefix/regenerate'/f'checkpoint_{pnum}_100.npz')
a=[saved[f'arr_{i}'] for i in range(n)]
def fn(x): return np.linalg.norm(x.ravel())
def adj(x): return x.conj().T
sums=0; incl=0; maximum=0.; st=time.time()
def gate(j,right):
    x,y=a[j:j+2]
    l,_,m=x.shape
    _,_,r=y.shape
    orig=(x.reshape(2*l,m)@y.reshape(m,2*r)).reshape(l,2,2,r)
    B=(g0*orig+g1*orig.swapaxes(1,2)).reshape(2*l,2*r)
    try:
        u,sval,v=svd(B,full_matrices=False,check_finite=False,lapack_driver='gesdd')
    except np.linalg.LinAlgError:
        u,sval,v=svd(B,full_matrices=False,check_finite=False,lapack_driver='gesvd')
    k=min(rank,max(1,np.count_nonzero(sval>1e-12)))
    if right:
        W=u[:,:k]; Y=sval[:k,None]*v[:k]; orth=adj(W)@W
        err=fn(adj(W)@B-Y)
        R=B-W@Y
        a[j]=W.reshape(l,2,k); a[j+1]=Y.reshape(k,2,r)
    else:
        W=v[:k]; Y=u[:,:k]*sval[None,:k]; orth=W@adj(W)
        err=fn(B@adj(W)-Y)
        R=B-Y@W
        a[j]=Y.reshape(l,2,k); a[j+1]=W.reshape(k,2,r)
    orth.flat[::k+1]-=1.
    eta=fn(orth)
    assert eta<3e-12 and sval[0]<=1.01 and fn(Y)<1.01
    return fn(R)+3e-9, err+3e-9
def observe(d):
    env=np.ones((1,1))
    for j,site in enumerate(a[:d+1]):
        u,v=site[:,0,:],site[:,1,:]
        left=env@u;right=env@v
        if j==d:
            mass=np.vdot(u,left).real+np.vdot(v,right).real
            return (np.vdot(v,right).real/mass,abs(np.vdot(v,left))/mass)
        env=adj(u)@left+adj(v)@right
def go():
    global sums,incl,maximum
    with out.open('w') as f:
        w=csv.writer(f);w.writerow(('t','range_error','discard_error','maxerr',*(v for d in sites for v in (f'y{d}',f'u{d}')),'wall_s'))
        for jstep in range(first*s-1,last*s-1,-1):
            a[0][:,1,:]*=ex
            for right,ids in ((True,range(n-1)),(False,range(n-2,-1,-1))):
                e2=0
                for j in ids:
                    e,r=gate(j,right)
                    # Store residual upper bounds on a fixed outward grid.
                    ie=ceil(e*1e13)+1; ir=ceil(r*1e13)+1
                    e2+=ie*ie; incl+=ir;maximum=max(maximum,e)
                sums+=isqrt(e2)+1
            a[0][:,1,:]*=ex
            if jstep % (s//8) == 0:
                row=[str(F(jstep,s)),str(F(incl,10**13)),str(F(sums,10**13)),maximum,*(v for d in sites for v in observe(d)),time.time()-st]
                w.writerow(row);f.flush()
                
        print(out,flush=True)
if __name__=='__main__':go()
