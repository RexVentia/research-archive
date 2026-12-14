"""Independent small-chain checks of neutral-sector reconstruction and the phase witness."""
import csv
from fractions import Fraction
from itertools import combinations
from math import comb, log, sqrt
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply
from scipy.stats import hypergeom, binom

here=Path(__file__).resolve().parent

def basis(n,k):
    if k is None: return np.arange(1<<n,dtype=np.int64)
    return np.array(sorted(sum(1<<j for j in subset) for subset in combinations(range(n),k)),dtype=np.int64)

def generator(n,bs):
    pos={int(x):i for i,x in enumerate(bs)}
    diag=np.array([float(x&1) for x in bs])
    rr=[];cc=[]
    for i,x in enumerate(bs):
        for j in range(n-1):
            if ((x>>j)^(x>>(j+1)))&1:
                rr.append(i);cc.append(pos[int(x^(3<<j))]);diag[i]+=.5
    return (diags(diag)+coo_matrix(([-.5]*len(rr),(rr,cc)),shape=(len(bs),len(bs)))).tocsr()

def pair(psi,bs,d,js):
    # sigma^+=|1><0|, sigma^-=|0><1|.  The exchange is charge neutral.
    pos={int(x):i for i,x in enumerate(bs)}
    ans=0j
    for j in js:
        orig=np.where(((bs>>d)&1==0)&((bs>>j)&1==1))[0]
        des=[pos[int(bs[i]^(1<<d)^(1<<j))] for i in orig]
        ans+=np.vdot(psi[des],psi[orig])/len(js)
    return ans

def main():
    worst_identity=0.; worst_tv=0.
    with (here/'sector_checks.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('N','p','theta','target','reference','uniform_pair_real','uniform_pair_imag','Dicke_pair_real','Dicke_pair_imag','number_sector_mixture_residual','phase_reference_residual','phase_reference_bound_with_observed_q'))
        for n in (8,12):
            d=1;js=range(n//2,n); full=basis(n,None)
            kcount=np.array([int(i).bit_count() for i in full]);H=generator(n,full)
            for p in (.25,.5):
                cp=sqrt(p*(1-p));initial=np.sqrt((1-p)**(n-kcount)*p**kcount)
                for t in (0.,1.5,3.0):
                    psi=expm_multiply(-1j*t*H,initial)
                    zero=full[((full>>d)&1)==0];m=np.vdot(psi[zero^(1<<d)],psi[zero])
                    a=pair(psi,full,d,js);mixture=0j; value=None
                    for k in range(n+1):
                        bs=basis(n,k);h=generator(n,bs);u=expm_multiply(-1j*t*h,np.ones(len(bs))/sqrt(len(bs)))
                        z=pair(u,bs,d,js);mixture+=comb(n,k)*p**k*(1-p)**(n-k)*z
                        if k==int(n*p):value=z
                    # Exact formula for each observed projector q_j=1-<a|rho_j|a>.
                    defect=[]
                    for j in js:
                        empty=full[((full>>j)&1)==0]
                        y=np.sum(abs(psi[empty^(1<<j)])**2)
                        msite=np.vdot(psi[empty^(1<<j)],psi[empty])
                        defect.append(1-((1-p)*(1-y)+p*y+2*cp*msite.real))
                    q=max(0,np.mean(defect)); actual=abs(a-cp*m);bound=sqrt(q)+2*cp*q
                    assert actual<=bound+3e-12 and abs(a-mixture)<2e-12
                    worst_identity=max(worst_identity,abs(a-mixture))
                    w.writerow((n,p,t,d,f'{js.start}-{js.stop-1}',a.real,a.imag,value.real,value.imag,abs(a-mixture),actual,bound))
            for m in range(1,n):
                xs=np.arange(m+1)
                for k in (n//4,n//2):
                    tv=np.sum(np.abs(hypergeom.pmf(xs,n,k,m)-binom.pmf(xs,m,k/n)))
                    bound=sqrt(m*(m-1)/((n-1)*(n-m+1)))
                    assert tv<=bound+2e-12
                    worst_tv=max(worst_tv,tv-bound)
    print('12 exact-diagonalization comparisons; maximal sector-mixture residual',worst_identity,'trace norm bound violation',worst_tv)
if __name__=='__main__':main()
