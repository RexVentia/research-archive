"""Finite open XXX chain, symmetric sweep with adaptive MPS rank, in the physical spin basis.
Run without optimized-Python flags. Each argument set computes a single initial tilt.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.special import entr
from scipy.linalg import svd

def simulate(n, dimension, steps_per_unit, stop, p, sample):
    step = 1/steps_per_unit
    a=[np.array([np.sqrt(1-p),np.sqrt(p)],dtype=complex).reshape(1,2,1) for _ in range(n)]
    phase=np.exp(-.5j*step)
    c0,c1=(1+phase)/2,(1-phase)/2
    def gate(j,right):
        x,y=a[j:j+2]
        l,_,m=x.shape
        _,_,r=y.shape
        b=(x.reshape(2*l,m)@y.reshape(m,2*r)).reshape(l,2,2,r)
        b=c0*b+c1*b.swapaxes(1,2)
        u,s,v=svd(b.reshape(2*l,2*r),full_matrices=False,check_finite=False,lapack_driver='gesvd',overwrite_a=True)
        k=min(dimension,max(1,np.count_nonzero(s>1e-12)))
        if right:
            a[j]=u[:,:k].reshape(l,2,k)
            a[j+1]=(s[:k,None]*v[:k]).reshape(k,2,r)
        else:
            a[j]=(u[:,:k]*s[None,:k]).reshape(l,2,k)
            a[j+1]=v[:k].reshape(k,2,r)
        return np.sum(s[k:]**2)
    file=Path(__file__).parent/f'N{n}_D{dimension}_step{steps_per_unit}_p{int(100*p)}.csv'
    with file.open('w') as h:
        h.write('theta,d,asymmetry,occupation,coherence_abs,accumulated_discarded_weight\n')
        discarded=0.
        for k in range(1,stop*steps_per_unit+1):
            a[0][:,1,:]*=phase
            for j in range(n-1):
                discarded+=gate(j,True)
            for j in range(n-2,-1,-1):
                discarded+=gate(j,False)
            a[0][:,1,:]*=phase
            if k%max(1,steps_per_unit//sample):continue
            env=np.ones((1,1))
            for j,site in enumerate(a):
                left=site[:,0,:];right=site[:,1,:]
                z0=env.T@left
                z1=env.T@right
                rho00=np.vdot(left,z0).real
                rho11=np.vdot(right,z1).real
                off=np.vdot(right,z0)
                tr=rho00+rho11
                z=rho11/tr; coh=abs(off)/tr
                sm=np.clip((1-np.hypot(1-2*z,2*coh))/2,0,.5)
                asym=entr(z)+entr(1-z)-entr(sm)-entr(1-sm)
                h.write(f'{k/steps_per_unit},{j},{asym:.12g},{z:.12g},{coh:.12g},{discarded:.8g}\n')
                env=z0.T@left.conj()+z1.T@right.conj()
            h.flush()
    return file

if __name__=='__main__':
    px=argparse.ArgumentParser()
    for k in ('n','dim','steps','stop','sample'):px.add_argument('--'+k,type=int,required=True)
    px.add_argument('--p',type=float,required=True)
    q=px.parse_args()
    print(simulate(q.n,q.dim,q.steps,q.stop,q.p,q.sample))
