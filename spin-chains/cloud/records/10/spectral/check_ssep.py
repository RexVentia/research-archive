"""Independent finite-volume spin, source-SSEP, and one-point checks."""
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import expit

def matrices(n,center):
    configs=range(1<<n); rr=[];cc=[];v=[]
    for k in configs:
        for i in range(n-1):
            if ((k>>i)^(k>>(i+1)))&1:
                dest=k^(3<<i)
                rr.extend([k,dest]);cc.extend([k,k]);v.extend([0.5,-0.5])
    ex=coo_matrix((v,(rr,cc)),shape=(1<<n,)*2).tocsr()
    field=1<<center
    K=ex+diags([bool(k&field) for k in configs],dtype=float)
    rr=[];cc=[];v=[]
    for k in configs:
        if not (k&field):
            rr.extend([k,k|field]);cc.extend([k,k]);v.extend([-1,1])
    S=-ex+coo_matrix((v,(rr,cc)),shape=ex.shape).tocsr()
    return K,S

def run():
    rows=[]
    n=11
    number=np.array([v.bit_count() for v in range(1<<n)])
    for name,pos in [('half',0),('full',n//2)]:
        K,S=matrices(n,pos)
        vacuum=np.zeros(1<<n);vacuum[0]=1
        for t in (1,4,10):
            eta=expm_multiply(t*S,vacuum)
            U=eta @ number
            for p in (0.25,0.5):
                psi=np.sqrt(p)**number*np.sqrt(1-p)**(n-number)
                lhs=psi @ expm_multiply(-t*K,psi)
                rhs=eta @ (1-p)**number
                lower=(1-p)**U
                upper=np.exp(-p*U)
                assert abs(lhs-rhs)<2e-12 and lower<lhs<upper
                rows.append([name,n,pos,p,t,lhs,rhs,lower,upper,abs(lhs-rhs)])
    with (Path(__file__).parent/'ssep.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['geometry','N','field_index','p','s','quantum_L','particle_count_mgf','Jensen_lower','product_upper','abs_difference']);w.writerows(rows)
if __name__=='__main__':
    run()
