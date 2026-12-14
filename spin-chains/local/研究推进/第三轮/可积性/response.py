"""Compare the half-line response formulas with independent open-chain evolution.

K conserves total Z. Its prefix energy derivatives are evaluated by
propagating the input amplitudes multiplied by Z, Z^2 and the Z dipole.
Direct X,Y instead use the overlaps of two distinct charge sectors.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


def operator(n,j):
    i=np.arange(2**n)
    diag=(i&1).astype(float)
    a=[]; b=[]
    for l in range(j):
        rows=i[(((i>>l)^(i>>(l+1)))&1)==1]
        diag[rows]+=0.5
        a.append(rows)
        b.append(rows^(3<<l))
    a=np.concatenate(a+[i[:0]])
    b=np.concatenate(b+[i[:0]])
    return coo_matrix((np.r_[-0.5*np.ones(len(a)),diag],
                       (np.r_[a,i],np.r_[b,i])),shape=(len(i),)*2).tocsr()


def compare(n,p):
    m=1-2*p
    g=2*np.sqrt(p*(1-p))
    ind=np.arange(2**n)
    Z=np.zeros(len(ind))
    M=Z.copy()
    for l in range(n):
        z=1-2*((ind>>l)&1)
        Z+=z
        M+=l*z
    psi=(1-p)**((n+Z)/4)*p**((n-Z)/4)
    H=Z-n*m
    V=M-n*(n-1)*m/2
    modes=np.stack([psi,H*psi,(H**2-n*g*g)*psi,V*psi],axis=1)
    K=operator(n,n-1)
    pref={d:operator(n,d) for d in (0,1,3)}
    for step,state in enumerate(expm_multiply(-1j*K,modes,start=0,stop=2.5,num=6)):
        a,b,c,v=state.T
        for d,L in pref.items():
            h=L@a
            u=np.vdot(h,b).real
            uu=np.vdot(h,c).real  # [H,L(t)] = 0
            z=np.vdot(h,v)
            x=-2/g*(uu+(1+2*m)*u+2*m*z.real)
            y=4/g*z.imag
            rows=ind[((ind>>d)&1)==0]
            direct=2*np.vdot(a[rows],a[rows+(1<<d)])
            yield [n,p,d,step/2,direct.real,direct.imag,x,y,abs(direct-(x+1j*y))]


if __name__=='__main__':
    with (Path(__file__).parent/'response.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('N p d t direct_X direct_Y energy_X energy_Y error'.split())
        for n in (7,10,13,16):
            for p in (.5,.25,.7):
                data=list(compare(n,p))
                print(n,p,max(r[-1] for r in data),flush=True)
                w.writerows(data)
                f.flush()
