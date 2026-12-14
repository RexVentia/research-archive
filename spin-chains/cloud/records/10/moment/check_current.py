"""Finite-chain checks on the sign, normalization and factor 1/2 in the current.
Uses the original spin basis. The proof of the infinite-volume bound is analytic.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigh

I=np.eye(2)
up=np.diag([0.,1.])
swap=np.eye(4)[[0,2,1,3]]
h=(np.eye(4)-swap)/2

def embed(operator, size, pos, width):
    return np.kron(np.eye(2**pos),np.kron(operator,np.eye(2**(size-pos-width))))

def run():
    rows=[]
    for end in (True,False):
        n=7
        field=0 if end else n//2
        geometry='end' if end else 'interior'
        hams=[embed(h,n,j,2) for j in range(n-1)]
        H=embed(up,n,field,1)+sum(hams)
        vals,U=eigh(H)
        coords=np.arange(n)-field
        for p in (.5,.25):
            a=np.array([np.sqrt(1-p),np.sqrt(p)])
            w=1.
            for j in range(n):
                w=np.kron(w,a)
            w=U.T@w
            defect=I-np.outer(a,a)
            ds=[embed(defect,n,j,1) for j in range(n)]
            M=sum(j*j*d for j,d in zip(coords,ds))
            jump=1j*(h@np.kron(I,defect)-np.kron(I,defect)@h)
            currents=[embed(jump,n,j,2) for j in range(n-1)]
            # Exact matrix continuity on the finite open chain, independent of state.
            moment_rate=1j*(H@M-M@H)
            rate_from_bonds=sum((2*j+1)*J for j,J in zip(coords,currents))
            assert np.max(abs(rate_from_bonds-moment_rate))<1e-13
            for t in (1.,3.,7.):
                psi=U@(np.exp(-1j*vals*t)*w)
                def ex(o):
                    return float(np.real(np.vdot(psi,o@psi)))
                observed=ex(M)
                bound=np.sqrt(2*p)*t+2.5*p*t*t
                qs=np.array([ex(d) for d in ds])
                singlets=np.array([ex(bond) for bond in hams])
                js=np.abs(np.array([ex(current) for current in currents]))
                local=np.sqrt(np.maximum(singlets,0)*np.maximum(qs[:-1]+qs[1:],0))
                assert np.all(js<=local+1e-12) and observed<=bound+1e-12
                rows.append((geometry,p,t,observed,bound,max(js),max(local)))
    with Path(__file__).with_name('finite_current_check.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['geometry','p','theta','observed_M2','rigorous_bound','largest_bond_current','largest_local_upper_bound'])
        writer.writerows(rows)
    print(len(rows),'sample states checked; continuity matrices agree in both geometries')
if __name__=='__main__':
    run()
