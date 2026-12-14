"""MPS proposal + local residual verifier; hashes and interval replay are separate."""
import sys, csv, time
import numpy as np
from scipy.linalg import svd
from fractions import Fraction as F
from math import factorial, sqrt, ceil
from pathlib import Path
pnum, n, s, rank, first, last = map(int,sys.argv[1:])
p=pnum/4
out=Path(__file__).parent/f'run_{first}_{pnum}_{n}_{s}_{rank}.csv'
dt=F(1,2*s)
ex=sum((complex(float((-1)**(j//2)*dt**j/factorial(j)),0) if j%2==0 else complex(0,-float((-1)**(j//2)*dt**j/factorial(j)))) for j in range(14))
g0,g1=(1+ex)/2,(1-ex)/2
base=Path(__file__).resolve().parent
if first==75:
    source_file=base.parent/'new-prefix'/'regenerate'/f'checkpoint_{pnum}_75.npz'
elif first==88:
    source_file=base/f'state_75_{pnum}_88.npz'
elif first==126:
    source_file=base/f'state_100_{pnum}_126.npz'
elif first==132:
    source_file=base/f'state_120_{pnum}_132.npz'
elif first==120:source_file=base.parent/'work24'/f'checkpoint_{pnum}_120.npz'
else:source_file=base.parent/'next-certs'/'continuation'/f'checkpoint_{pnum}_{first}.npz'
saved=np.load(source_file)
a=[saved[f'arr_{i}'] for i in range(n)]
assert n==114 and rank<=120
def fn(x): return np.linalg.norm(x.ravel())
def adj(x): return x.conj().T
sums=0.; incl=0.; maximum=0.; st=time.time()
def gate(j,right):
    x,y=a[j:j+2]
    l,_,m=x.shape
    _,_,r=y.shape
    orig=(x.reshape(2*l,m)@y.reshape(m,2*r)).reshape(l,2,2,r)
    B=(g0*orig+g1*orig.swapaxes(1,2)).reshape(2*l,2*r)
    u,sval,v=svd(B,full_matrices=False,check_finite=False,lapack_driver='gesdd')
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
    return fn(R)+16e-10, err+16e-10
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
        w=csv.writer(f);w.writerow(('t','range_error','discard_error','maxerr',*[f'{letter}{d}' for d in range(20,30) for letter in 'yu'],'wall_s'))
        for jstep in range(first*s+1,last*s+1):
            a[0][:,1,:]*=ex
            for right,ids in ((True,range(n-1)),(False,range(n-2,-1,-1))):
                e2=0
                for j in ids:
                    e,r=gate(j,right)
                    # Store residual upper bounds on a fixed outward grid.
                    ie=ceil(e*1e13)+1; ir=ceil(r*1e13)+1
                    e2+=ie*ie; incl+=ir*1e-13;maximum=max(maximum,e)
                sums+=(ceil(sqrt(e2))+1)*1e-13
            a[0][:,1,:]*=ex
            if jstep%(s//10)==0:
                if jstep%(10*s)==0 or jstep==last*s:
                    np.savez(out.with_name(f'state_{first}_{pnum}_{jstep//s}.npz'),*a)
                row=[jstep/s,incl,sums,maximum,*[a for d in range(20,30) for a in observe(d)],time.time()-st]
                w.writerow(row);f.flush()
        print(out,flush=True)
if __name__=='__main__':go()
