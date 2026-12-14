"""Single-site field quench of a globally tilted pure Heisenberg ferromagnet."""
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq
from boundary import binary_entropy

ROOT=Path(__file__).resolve().parent
POPS=np.array([.10,.25,.50])
DISTANCES=tuple(range(8))
HFIELD=1.

def hamiltonian(length):
    dim=1<<length
    states=np.arange(dim)
    diag=HFIELD*(states&1).astype(float)
    rows=[];cols=[];entries=[]
    for j in range(length-1):
        different=(((states>>j)^(states>>(j+1)))&1).astype(bool)
        ind=states[different]
        rows.append(ind)
        cols.append(ind^(3<<j))
        entries.append(np.full(len(ind),-.5))
        diag[different]+=.5
    rows.append(states);cols.append(states);entries.append(diag)
    return coo_matrix((np.concatenate(entries),(np.concatenate(rows),np.concatenate(cols))),
                      shape=(dim,dim)).tocsr()

def main():
    (ROOT/'results').mkdir(exist_ok=True)
    records=[]
    roots=[]
    for length in (10,14,16):
        H=hamiltonian(length)
        states=np.arange(1<<length)
        n=np.array([int(i).bit_count() for i in states])
        state=np.column_stack([(1-p)**((length-n)/2)*p**(n/2) for p in POPS]).astype(complex)
        inputs=state[:,1:].copy()
        masks=[states[(states&(1<<d))==0] for d in DISTANCES]
        maxnorm=0.
        for start in range(0,16,2):
            block=expm_multiply(-1j*H,state,start=0,stop=2,num=17,endpoint=True,
                                traceA=-1j*H.diagonal().sum())
            for it,wave in enumerate(block):
                if start and it==0:continue
                t=start+it/8
                maxnorm=max(maxnorm,float(np.max(np.abs(np.sum(abs(wave)**2,axis=0)-1))))
                for d,mask in zip(DISTANCES,masks):
                    empty,excited=wave[mask],wave[mask|(1<<d)]
                    p=np.sum(abs(excited)**2,axis=0)
                    coherence=np.sum(empty*excited.conj(),axis=0)
                    det=np.maximum(p*(1-p)-abs(coherence)**2,0)
                    eig=2*det/(1+np.sqrt(np.maximum(1-4*det,0)))
                    vals=binary_entropy(p)-binary_entropy(eig)
                    records.append([length,t,d,*vals])
            state=block[-1].copy()
        for d,mask in zip(DISTANCES,masks):
            subset=np.array([v for v in records if v[0]==length and v[2]==d])
            diff=subset[:,5]-subset[:,4]
            changes=np.flatnonzero((diff[:-1]>0)&(diff[1:]<=0))
            if not len(changes): continue
            k=changes[0]
            left,right=subset[k,1],subset[k+1,1]
            def gap(t):
                w=expm_multiply((-1j*t)*H,inputs,traceA=-1j*t*H.diagonal().sum())
                empty,excited=w[mask],w[mask|(1<<d)]
                p=np.sum(abs(excited)**2,axis=0)
                c=np.sum(empty*excited.conj(),axis=0)
                det=np.maximum(p*(1.-p)-abs(c)**2,0)
                lam=2*det/(1+np.sqrt(np.maximum(0,1.-4*det)))
                a=binary_entropy(p)-binary_entropy(lam)
                return a[1]-a[0]
            roots.append([length,d,brentq(gap,left,right,xtol=1e-9)])
        print('length',length,'norm residual',maxnorm,flush=True)
    with (ROOT/'results'/'tilted.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['L','Jt','d','p0.10','p0.25','p0.50']);w.writerows(records)

    with (ROOT/'results'/'tilted_crossings.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['L','d','first_Jt_p050_vs_p025'])
        writer.writerows(roots)

if __name__=='__main__':main()
