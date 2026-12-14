"""Post-hoc replacement of the theta=100 starting radius by a verified nearby center."""
from latecheck import *
from decide import sqrtb
import numpy as np
from math import ceil

def improved(p,early=False):
    when=90 if early else 100
    prefix="early" if early else "refine"
    r=94 if p==2 else 76
    with (folder/f'{prefix}_{p}_114_42_{r}.csv').open() as ff: row=next(q for q in csv.DictReader(ff) if F(q['t'])==when)
    prior=sum(errors(p,F(when-10),local=True)[1])+F(1,10**12)
    if not early and (folder/f'early_{p}_90.npz').exists():
        prior=min(prior,improved(p,True)[-1])
    refined=prior+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+energy_strang(114,42,F(10),F(p,4),charge_constant(F(p,4)))
    old=np.load(base/'continuation'/f'checkpoint_{p}_{when}.npz');new=np.load(folder/f'{prefix}_{p}_{when}.npz')
    X=np.ones((1,1),dtype=np.complex128)
    # Right-canonical tails; every exact mixed transfer acts contractively in operator norm.
    # Each roundoff/polar discrepancy in the stored contraction is at most 8e-10 (README).
    for j in range(113,-1,-1):
        A=old[f'arr_{j}']; B=new[f'arr_{j}']
        assert np.linalg.norm(X,ord='fro')<=1.02*np.sqrt(min(X.shape))
        if j==0:
            na=F(str(np.vdot(A,A).real))+F(1,10**11);nb=F(str(np.vdot(B,B).real))+F(1,10**11)
            assert max(na,nb)<F(10001,10000)
        X=sum(A[:,s,:]@X@B[:,s,:].conj().T for s in (0,1))
    oc=F(str(abs(X[0,0])))-F(920,10**10)
    diff=sqrtb(max(F(0),na+nb-2*oc))[1];return refined,diff,refined+diff
if __name__=='__main__':
    with (folder/'bridge.csv').open('w') as ff:
        w=csv.writer(ff);w.writerow(['pnum','refined_state_radius','state_distance','transferred_radius','original_radius'])
        for p in (2,1):
            r,d,s=improved(p);w.writerow([p,*[outward(x,True,10**10) for x in (r,d,s,start(p))]]);print(p,float(r),float(d),float(s),flush=True)
