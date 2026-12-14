"""Independent N=18 pure-state evolution under a longitudinal end-field quench."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply
from scipy.special import entr

ROOT=Path(__file__).resolve().parent


def hamiltonian(n):
    swap=csr_matrix(np.eye(4)[[0,2,1,3]])
    bond=(eye(4)-swap)*.5
    prod=lambda a,b:kron(a,b,format='csr')
    H=prod(diags([0.,1.]),eye(2**(n-1)))
    for j in range(n-1):
        H+=prod(eye(2**j),prod(bond,eye(2**(n-j-2))))
    return H


def gaps(w,n,weight,distances):
    val=[]
    for vec in (w,w*weight):
        sites=[]
        for d in distances:
            sub=np.moveaxis(vec.reshape((2,)*n),d,0).reshape(2,-1)
            rho=sub@sub.conj().T
            sites.append(entr(rho.diagonal().real).sum()-entr(np.maximum(np.linalg.eigvalsh(rho),0)).sum())
        val.append(np.array(sites))
    return val[0]-val[1]


def main(n=18,steps=8):
    distances=[0,1,4,7,8]
    counts=np.fromiter((i.bit_count() for i in range(2**n)),int)
    weight=np.sqrt(.5**counts*1.5**(n-counts))
    H=-1j*hamiltonian(n)
    tr=H.diagonal().sum()
    psi=np.ones(2**n,dtype=complex)*2**(-n/2)
    crossings={}
    maxerr=0.
    sampled=[]
    for t in range(16):
        waves=expm_multiply(H,psi,start=0,stop=1,num=steps+1,traceA=tr)
        prev=gaps(waves[0],n,weight,distances)
        if t==0:
            sampled.extend((0.,d,g) for d,g in zip(distances,prev))
        for i in range(1,steps+1):
            cur=gaps(waves[i],n,weight,distances)
            sampled.extend((t+i/steps,d,g) for d,g in zip(distances,cur))
            maxerr=max(maxerr,abs(np.vdot(waves[i],waves[i]).real-1))
            for j,d in enumerate(distances):
                if d not in crossings and prev[j]>0>cur[j]:
                    def gap_at(v):
                        aug=expm_multiply(v*H,waves[i-1],traceA=v*tr)
                        return gaps(aug,n,weight,[d])[0]
                    dt=brentq(gap_at,0,1/steps,xtol=2e-10)
                    crossings[d]=t+(i-1)/steps+dt
            prev=cur
        psi=waves[-1].copy()
    out=ROOT/'results'
    out.mkdir(exist_ok=True)
    suffix='' if steps==8 else f'_dt1over{steps}'
    pd.DataFrame([(n,d,crossings.get(d,np.nan),maxerr) for d in distances],columns=['N','d','first_Jt','max_norm_error']).to_csv(out/f'xxx18{suffix}.csv',index=False)
    pd.DataFrame(sampled,columns=['Jt','d','gap']).to_csv(out/f'xxx18_grid{suffix}.csv',index=False)
    print(crossings,maxerr,flush=True)


if __name__=='__main__':
    import argparse
    args=argparse.ArgumentParser()
    args.add_argument('--steps',type=int,default=8)
    main(steps=args.parse_args().steps)
