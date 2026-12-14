"""Certified mixed overlap distance from the high-rank theta=120 center to the original restart."""
from fractions import Fraction as F
from pathlib import Path
import csv,sys
import numpy as np
from analyze import folder,core
from decide import sqrtb

def distance(p):
    old=np.load(folder.parent/'work24'/f'checkpoint_{p}_120.npz')
    new=np.load(folder/f'state_100_{p}_120.npz')
    X=np.ones((1,1),dtype=np.complex128)
    for j in range(113,-1,-1):
        A=old[f'arr_{j}'];B=new[f'arr_{j}']
        assert max(*A.shape,*B.shape)<=118
        assert np.linalg.norm(X,ord='fro')<=1.02*np.sqrt(min(X.shape))
        if j==0:
            na=F(str(np.vdot(A,A).real))+F(1,10**11)
            nb=F(str(np.vdot(B,B).real))+F(1,10**11)
            assert max(na,nb)<F(10001,10000)
        X=sum(A[:,s,:]@X@B[:,s,:].conj().T for s in range(2))
    # Every roundoff and polar change costs less than 4e-9 in transfer operator norm.
    # The last tensor norms are bounded by 1.01, so add 460e-9 to the overlap, including abs.
    oc=F(str(abs(X[0,0])))-F(460,10**9)
    return sqrtb(max(F(0),na+nb-2*oc))[1]

if __name__=='__main__':
    for p in map(int,sys.argv[1:]):
        d=distance(p)
        with (folder/f'join120_{p}.csv').open('w') as f:
            w=csv.writer(f);w.writerow(['p','distance']);w.writerow([p,core.outward(d,True,10**12)])
        print(p,float(d),flush=True)
