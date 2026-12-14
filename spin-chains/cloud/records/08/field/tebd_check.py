"""Independent finite-open-chain check in the original spin basis using a symmetric gate sweep.

Run with single-threaded BLAS. Results are numerical comparisons, not certified error bounds.
"""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import csv
import numpy as np

def evolve(n, bond_dimension, steps, stop, p, sites):
    step = 1/steps
    a = [np.array([np.sqrt(1-p),np.sqrt(p)],dtype=complex).reshape(1,2,1) for _ in range(n)]
    phase=np.exp(-1j*step/2)
    c0=(1+phase)/2
    c1=(1-phase)/2
    def apply(j,right):
        block = np.tensordot(a[j],a[j+1],axes=1)
        block = c0*block + c1*block.swapaxes(1,2)
        l,_,_,r=block.shape
        u,s,v=np.linalg.svd(block.reshape(2*l,2*r),full_matrices=False)
        m=min(bond_dimension,len(s))
        if right:
            a[j]=u[:,:m].reshape(l,2,m)
            a[j+1]=(s[:m,None]*v[:m]).reshape(m,2,r)
        else:
            a[j]=(u[:,:m]*s[None,:m]).reshape(l,2,m)
            a[j+1]=v[:m].reshape(m,2,r)
    def diag_entropy(weights):
        s=np.asarray(weights)
        s=s[s>0]
        return -np.dot(s,np.log(s))
    out={}
    for k in range(1,int(stop*steps)+1):
        a[0][:,1,:]*=phase
        for j in range(n-1): apply(j,True)
        for j in range(n-2,-1,-1): apply(j,False)
        a[0][:,1,:]*=phase
        if k%(steps//4): continue
        env = np.ones((1,1))
        for j,site in enumerate(a[:max(sites)+1]):
            if j in sites:
                rho=np.einsum('ab,aic,bjc->ij',env,site,site.conj(),optimize=True)
                rho/=rho.trace()
                out[(k/steps,j)]=diag_entropy(rho.diagonal().real)-diag_entropy(np.linalg.eigvalsh(rho))
            env=np.einsum('ab,aic,bid->cd',env,site,site.conj(),optimize=True)
    return out

def main():
    parser=ArgumentParser()
    parser.add_argument('--n',type=int,default=38)
    parser.add_argument('--bond',type=int,default=8)
    parser.add_argument('--steps',type=int,default=8)
    parser.add_argument('--stop',type=int,default=28)
    args=parser.parse_args()
    assert args.steps%4==0 and args.n>15
    A,B=[evolve(args.n,args.bond,args.steps,args.stop,p,list(range(9,15))) for p in (.5,.25)]
    path=Path(__file__).resolve().parent/f'tebd_N{args.n}_D{args.bond}_step1over{args.steps}.csv'
    with path.open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(('theta','distance','gap_nats'))
        for (t,j) in A:
            writer.writerow([str(Fraction(t)),j,A[t,j]-B[t,j]])
    for t,j in [(16.25,9),(21.,10),(25.,11),(25.25,11),(27.25,12)]:
        if (t,j) in A: print(t,j,A[t,j]-B[t,j],flush=True)
if __name__=='__main__': main()
