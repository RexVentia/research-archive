"""Independent finite-volume checks of the moments and the initial rotation rate."""
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix,diags

def check(n, site, p):
    size=1<<n
    ids=np.arange(size)
    H=coo_matrix((size,size),dtype=float).tocsr()
    for i in range(n-1):
        change=((ids>>i)^(ids>>(i+1)))&1
        cid=ids[change!=0]
        H+=coo_matrix((np.r_[np.full(len(cid),.5),np.full(len(cid),-.5)],(np.r_[cid,cid^(3<<i)],np.r_[cid,cid])),shape=(size,size)).tocsr()
    occ=((ids>>site)&1)
    right=((ids>>(site+1))&1)
    K=H+diags(occ,dtype=float)
    # O=l_site^dagger l_right
    sources=ids[(occ==0)&(right==1)]
    dest=sources^((1<<site)|(1<<(site+1)))
    pop=np.fromiter((int(i).bit_count() for i in ids),int)
    psi=p**(.5*pop)*(1-p)**(.5*(n-pop))
    apply_K=K@psi
    moment=np.vdot(apply_K,K@apply_K).real
    dpsi=-1j*apply_K
    gprime=(np.vdot(dpsi[dest],psi[sources])+np.vdot(psi[dest],dpsi[sources])).imag
    e2=np.vdot(apply_K,H@apply_K).real
    bonds=1+(site>0)
    u=p*(1-p)
    assert abs(moment-p-bonds*u/2)<1e-12
    assert abs(gprime-u)<1e-12
    assert abs(e2-bonds*u/2)<1e-12
    assert abs(np.linalg.norm(apply_K)**2-p)<1e-12
    return (n,site,p,moment,p+bonds*u/2,gprime,u,e2,bonds*u/2)
if __name__=='__main__':
    with (Path(__file__).parent/'moment-check.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['sites','field_site','p','third_moment_matrix','third_moment_formula','gprime_zero_matrix','gprime_zero_formula','E_t2_matrix','E_t2_formula'])
        for site in (0,3):
            for p in (.25,.5):
                x=check(9,site,p)
                print(x)
                out.writerow(x)
