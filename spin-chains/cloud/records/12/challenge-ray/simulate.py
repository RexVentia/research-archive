"""Numerical split-step TEBD of the actual tilted XXX states on a long open chain.

Use OPENBLAS_NUM_THREADS=1. Output includes every sampled local density matrix.
The symmetric bond sweep is adapted from the manuscript's tebd_check.py.
"""
import argparse
import csv
from pathlib import Path
import numpy as np

def h(p):
    return -p*np.log(p)-(1-p)*np.log1p(-p) if 0<p<1 else 0.
def simulate(n,D,S,T,p,sites):
    dt=1/S
    # Active singular values below this *numerical* threshold are truncated.
    a=[np.array([np.sqrt(1-p),np.sqrt(p)],dtype=complex).reshape(1,2,1) for _ in range(n)]
    ph=np.exp(-1j*dt/2); c0=(1+ph)/2; c1=(1-ph)/2
    def apply(j,right):
        block=np.tensordot(a[j],a[j+1],axes=1)
        block=c0*block+c1*block.swapaxes(1,2)
        l,_,_,r=block.shape
        u,s,v=np.linalg.svd(block.reshape(2*l,2*r), full_matrices=False)
        m=min(D,max(1,int(np.count_nonzero(s>1e-13))))
        dropped=np.sum(s[m:]**2)
        if right:
            a[j]=u[:,:m].reshape(l,2,m)
            a[j+1]=(s[:m,None]*v[:m]).reshape(m,2,r)
        else:
            a[j]=(u[:,:m]*s[None,:m]).reshape(l,2,m)
            a[j+1]=v[:m].reshape(m,2,r)
        return dropped
    rows=[]; maxdiscard=0.; sumdiscard=0.
    for k in range(int(T*S)+1):
        if k:
            a[0][:,1,:]*=ph
            for right,indices in ((True,range(n-1)),(False,range(n-2,-1,-1))):
                for j in indices:
                    drop=apply(j,right)
                    maxdiscard=max(maxdiscard,drop)
                    sumdiscard+=drop
            a[0][:,1,:]*=ph
        if k%(S//4): continue
        env=np.ones((1,1))
        for j,site in enumerate(a[:max(sites)+1]):
            if j in sites:
                rho=np.einsum('ab,aic,bjc->ij',env,site,site.conj(),optimize=True)
                rho/=rho.trace()
                q=rho[1,1].real; coh=rho[0,1]; length=np.hypot(1-2*q,2*abs(coh)); small=np.clip((1-length)/2,0,0.5)
                rows.append((k/S,j,p,q,coh.real,coh.imag,length,small,h(q),h(small),h(q)-h(small),maxdiscard,sumdiscard))
            env=np.einsum('ab,aic,bid->cd',env,site,site.conj(),optimize=True)
    return rows
def main():
    arg=argparse.ArgumentParser(); arg.add_argument('--n',type=int,required=True);arg.add_argument('--D',type=int,required=True);arg.add_argument('--S',type=int,required=True);arg.add_argument('--T',type=int,required=True);arg.add_argument('--dmax',type=int,default=12);a=arg.parse_args()
    assert a.S%4==0 and a.n>a.dmax
    path=Path(__file__).with_name(f'sites_N{a.n}_D{a.D}_S{a.S}_T{a.T}.csv')
    with path.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('t','d','p','occupation','coh_real','coh_imag','bloch_length','small_eigenvalue','diagonal_entropy','entropy','asymmetry','max_discarded_weight','summed_discarded_weight'))
        for p in (.5,.25):
            w.writerows(simulate(a.n,a.D,a.S,a.T,p,list(range(a.dmax+1))));f.flush()
            print(a.n,a.D,a.S,p,flush=True)
if __name__=='__main__':main()
