"""Compute linearized gradient cost restriction from exact global charge and energy for available MPS centers."""
from pathlib import Path
import numpy as np
from math import atanh, sqrt
folder=Path(__file__).resolve().parents[1]/'work24'
S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def loc(a,O):
    return np.einsum('xy,iyj->ixj',O,a)
def evalc(psi,chi):
    n=len(psi)
    R=[None]*(n+1);R[n]=np.ones((1,1),complex)
    for j in range(n-1,-1,-1):
        R[j]=sum(psi[j][:,q]@R[j+1]@chi[j][:,q].conj().T for q in (0,1))
    L=np.ones((1,1),complex);Q=0;K=0
    for j in range(n):
        b=chi[j];a=psi[j]
        term=np.trace(b[:,1].conj().T@L@a[:,1]@R[j+1])
        Q+=term
        if j==0: K+=term
        if j+1<n:
            A=a[:,0]@psi[j+1][:,1]-a[:,1]@psi[j+1][:,0]
            B=b[:,0]@chi[j+1][:,1]-b[:,1]@chi[j+1][:,0]
            K+=np.trace(B.conj().T@L@A@R[j+2])/2
        L=sum(b[:,i].conj().T@L@a[:,i] for i in (0,1))
    return np.array([R[0][0,0],Q,K])
def summarize(p,fn):
    z=np.load(fn);psi=[z['arr_%d'%i] for i in range(len(z.files))]
    V=evalc(psi,psi).real; V/=V[0]
    left=np.ones((1,1),complex)
    for a in psi[:24]:
        left=sum(a[:,s].conj().T@left@a[:,s] for s in (0,1))
    a=psi[24]
    rho=np.array([[np.vdot(a[:,j],left@a[:,i]) for j in range(2)]for i in range(2)]);rho/=np.trace(rho)
    r=np.array([np.trace(rho@s).real for s in S])
    g=atanh(np.linalg.norm(r))/np.linalg.norm(r)*r;g[-1]-=atanh(r[-1])
    O=np.einsum('i,ijk->jk',g,S);v=np.trace(rho@O).real;chi=psi.copy();chi[24]=loc(a,O-v*np.eye(2))
    cov=evalc(psi,chi);cov-=cov[0]*V
    k=p*(1-p)
    Sigma=k*np.array([[len(psi),1],[1,1]])
    vh=np.trace(rho@(O-v*np.eye(2))@(O-v*np.eye(2))).real
    gain=cov[1:].real@np.linalg.solve(Sigma,cov[1:].real)/vh
    print(fn.name, 'p',p,'Q,K',V[1:],'gradient var',vh,'covQ,K',cov[1:],'witness variance lost',gain,'slope ratio',sqrt(1-gain))
if __name__=='__main__':
    for t in (110,113,120):
        for pn in (2,1):
            fn=folder/(f'tube/snapshot_{pn}_{t}.npz' if t==113 else f'checkpoint_{pn}_{t}.npz')
            if fn.exists():summarize(pn/4,fn)
