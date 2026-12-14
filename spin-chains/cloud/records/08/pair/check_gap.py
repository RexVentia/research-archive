"""Direct two-magnon simulations for the two-site entropy gap in exchange time."""
from pathlib import Path
from itertools import combinations
import csv
import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.special import entr
from check import finite_model

def entropy(a):
    return float(entr(np.clip(np.linalg.eigvalsh(a), 0, 1)).sum())

def block_gap(state, basis, block):
    idx={s:i for i,s in enumerate(basis)}
    start=idx[tuple(block)]
    end=max(b for a,b in basis)+1
    outside=[j for j in range(end) if j not in block]
    one=np.array([[state[idx[tuple(sorted((i,j)))]] for j in outside] for i in block])
    unit_one=one @ one.conj().T
    x=abs(state[start])**2
    m=float(unit_one.trace().real)
    def delta(p,u):
        rho=np.zeros((4,4),dtype=complex)
        rho[0,0]=1-p*(x+m)
        rho[-1,-1]=p*x
        rho[1:3,1:3]=p*unit_one
        rho[3,0]=np.sqrt(u)*state[start]
        rho[0,3]=rho[3,0].conj()
        initial=entropy(rho)
        rho[0,3]=rho[3,0]=0
        return entropy(rho)-initial
    return x,m,delta(.1,.09)-delta(.5,.1225)

def run():
    dest=Path(__file__).parent/'gap_two_site.csv'
    times=[0,1,2,3,4,5,8,12,16,24,32,48,64,96]
    with dest.open('w') as file:
        w=csv.writer(file)
        w.writerow(('N','theta','x','m','D_nats','pi_theta_x','D_over_asymptotic'))
        for n in (225,257):
            H,_,v=finite_model(2,n)
            basis=list(combinations(range(n),2))
            block=[n//2-1,n//2]
            evolved=v
            prev=0
            for theta in times:
                if theta!=prev:
                    evolved=expm_multiply((-0.5j*(theta-prev))*H,evolved)
                x,m,gap=block_gap(evolved,basis,block)
                scale=-.0325*np.log(theta)/(np.pi*theta) if theta>1 else np.nan
                w.writerow([n,theta,x,m,gap,np.pi*theta*x,gap/scale])
                prev=theta
if __name__=='__main__':
    run()
