"""Exact finite-volume identities evaluated by independent sparse real-time propagations."""
from pathlib import Path
from math import comb,sqrt
import csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

def exchange(n):
    x=np.arange(1<<n,dtype=np.int32)
    diag=(x&1).astype(float)
    row=[];col=[]
    for i in range(n-1):
        ids=x[(((x>>i)^(x>>(i+1)))&1)!=0]
        row.append(ids);col.append(ids^(3<<i));diag[ids]+=.5
    count=sum(map(len,row))
    return coo_matrix((np.r_[np.full(count,-.5),diag],
                      (np.concatenate([*row,x]),np.concatenate([*col,x]))),shape=(len(x),len(x))).tocsr()

def examine(n,t,d):
    H=exchange(n);idx=np.arange(1<<n,dtype=np.int32)
    weights=np.fromiter((int(i).bit_count() for i in idx),dtype=np.int32,count=len(idx))
    f=expm_multiply(-1j*t*H,np.ones(len(idx),dtype=complex))
    zero=idx[(idx&(1<<d))==0];one=zero|(1<<d)
    F0,F1=f[zero],f[one];bg=weights[zero]
    inter=np.conj(F1)*F0
    assert max(abs(np.sum(abs(f[weights==k])**2)/comb(n,k)-1) for k in range(n+1))<2e-12
    S=[np.vdot(F1[bg==j],F0[bg==j]) for j in range(n)]
    m=[S[k]/sqrt(comb(n,k)*comb(n,k+1)) for k in range(n)]
    for p in (.25,.5):
        a=p**(weights/2)*(1-p)**((n-weights)/2)
        psi=expm_multiply(-1j*t*H,a)
        c=np.vdot(psi[one],psi[zero])
        cshared=sqrt(p*(1-p))*np.sum(p**bg*(1-p)**(n-1-bg)*inter)
        probs=np.array([comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)])
        csum=np.dot(np.sqrt(probs[:-1]*probs[1:]),m)
        assert max(abs(c-csum),abs(c-cshared))<1e-12
        k=int(n*p)
        yield n,t,d,p,c.real,c.imag,m[k].real,m[k].imag,abs(c-m[k]),abs(c-csum)
if __name__=='__main__':
    rows=[]
    for n in [8,12,16]:
        rows.extend(examine(n,3.5,2))
    with Path(__file__).with_name('dicke_checks.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['N','theta','d','p','grand_re','grand_im','single_sector_re','single_sector_im','single_pair_difference','all_sector_resummation_difference']);w.writerows(rows)
    for r in rows: print(r[0],r[3],round(r[-2],6),r[-1])
