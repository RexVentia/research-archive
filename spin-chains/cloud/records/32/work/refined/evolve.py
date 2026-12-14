"""MPS proposal + local residual verifier; hashes and interval replay are separate."""
import sys, csv, time
import numpy as np
from scipy.linalg import svd
from fractions import Fraction as F
from math import factorial, sqrt, ceil
from pathlib import Path
pnum, n, s, rank, first, last = map(int,sys.argv[1:7])
mode=sys.argv[7] if len(sys.argv)>7 else 'forward'
assert mode in ('dense','reverse','forward','extend','fine130')
dense=mode=='dense'
reverse=mode=='reverse'
p=pnum/4
out=Path(__file__).parent/f'run_{first}_{pnum}_{n}_{s}_{rank}.csv'
if dense:out=out.with_name('dense_'+out.name)
if mode=='fine130':out=out.with_name('local_'+out.name)
if reverse:out=out.with_name('back_'+out.name)
dt=F(-1 if reverse else 1,2*s)
ex=sum((complex(float((-1)**(j//2)*dt**j/factorial(j)),0) if j%2==0 else complex(0,-float((-1)**(j//2)*dt**j/factorial(j)))) for j in range(14))
g0,g1=(1+ex)/2,(1-ex)/2
base=Path(__file__).resolve().parent
prior=base.parents[1]/'input'/'prior'
source_file=prior/'new-prefix'/'regenerate'/f'checkpoint_{pnum}_100.npz'
if first==110:
    source_file=base/f'state_100_{pnum}_110.npz'
elif first==120:
    source_file=prior/'work24'/f'checkpoint_{pnum}_120.npz'
if dense or reverse or mode=='fine130':source_file=base/f'state_100_{pnum}_{first}.npz'
if mode=='extend':source_file=base/f'state_110_{pnum}_{first}.npz'
saved=np.load(source_file)
a=[saved[f'arr_{i}'] for i in range(n)]
assert n==114 and first in (100,110,120,130,135) and rank<=150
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
    return fn(R)+3.0e-9, err+3.0e-9
def read_profile():
    env=np.ones((1,1))
    results=[]
    for j,site in enumerate(a[:39]):
        u,v=site[:,0,:],site[:,1,:]
        left=env@u;right=env@v
        mass=np.vdot(u,left).real+np.vdot(v,right).real
        z=np.vdot(v,left)/mass
        results.extend((np.vdot(v,right).real/mass,abs(z)))
        env=adj(u)@left+adj(v)@right
    return results
def go():
    global sums,incl,maximum
    with out.open('w') as f:
        w=csv.writer(f);w.writerow(('t','range_error','discard_error','maxerr',*[f'{letter}{d}' for d in range(39) for letter in 'yu'],'wall_s'))
        direction=-1 if reverse else 1
        for jstep in range(first*s+direction,last*s+direction,direction):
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
            if dense or mode in ('extend','fine130') or jstep%(s//4)==0:
                if jstep%(5*s)==0 or jstep==last*s:
                    np.savez(out.with_name(('dense_' if dense else 'back_' if reverse else 'local_' if mode=='fine130' else '')+f'state_{first}_{pnum}_{jstep//s}.npz'),*a)
                row=[str(F(jstep,s)) if dense or mode in ('extend','fine130') else jstep/s,incl,sums,maximum,*read_profile(),time.time()-st]
                w.writerow(row);f.flush()
        print(out,flush=True)
if __name__=='__main__':go()
