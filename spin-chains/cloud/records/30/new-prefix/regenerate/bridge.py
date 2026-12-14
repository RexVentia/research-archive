"""Transfer certified state radius at t=100 to old center, and expose direct radii."""
from pathlib import Path
from fractions import Fraction as F
import sys,csv
from functools import cache
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'work24'))
import latecheck as lc
from split_sharp import sharp
from decide import sqrtb
@cache
def data(p):
    rank=80 if p==2 else 66
    with (here/f'run_{p}_114_32_{rank}.csv').open() as f:
        return {F(r['t']):r for r in csv.DictReader(f) if r.get('wall_s')}
@cache
def rad(p,t):
    row=data(p)[t]
    return lc.errors(p,F(100),local=True)[1][0]+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+sharp(114,32,t-50,F(p,4))
def transfer(p):
    old=np.load(root/'next-certs'/'continuation'/f'checkpoint_{p}_100.npz')
    new=np.load(here/f'checkpoint_{p}_100.npz')
    X=np.ones((1,1),dtype=np.complex128)
    for j in range(113,-1,-1):
        A=old[f'arr_{j}'];B=new[f'arr_{j}']
        assert all(k<=94 for k in (*A.shape,*B.shape))
        assert np.linalg.norm(X,ord='fro')<=1.02*np.sqrt(min(X.shape))
        if j==0:
            na=F(str(np.vdot(A,A).real))+F(1,10**11)
            nb=F(str(np.vdot(B,B).real))+F(1,10**11)
            assert max(na,nb)<F(10001,10000)
        X=sum(A[:,s,:]@X@B[:,s,:].conj().T for s in range(2))
    overlap=F(str(abs(X[0,0])))-F(920,10**10)
    diff=sqrtb(max(F(0),na+nb-2*overlap))[1]
    return rad(p,F(100)),diff,rad(p,F(100))+diff
if __name__=='__main__':
    for p in map(int,sys.argv[1:] or (2,1)):
        result=transfer(p)
        with (here/f'bridge_{p}.csv').open('w') as f:
            w=csv.writer(f);w.writerow(['pnum','refined_radius','distance','transfer_radius'])
            w.writerow([p,*[lc.outward(x,True,10**12) for x in result]])
        print(p,[float(x) for x in result],flush=True)
