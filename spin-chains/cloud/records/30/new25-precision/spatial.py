"""One-site entropy gradients and spatial covariance in canonical MPS."""
from pathlib import Path
import numpy as np
from fractions import Fraction as F
from scipy.linalg import eigvalsh
import sys, functools
here=Path(__file__).resolve().parent
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def h(z):
    q=(1-z)/2
    return -q*np.log(max(q,1e-100))-(1-q)*np.log(max(1e-100,1-q))
def apply(E,A,O):
    return sum(A[:,s,:].conj().T@(E@A[:,a,:])*O[s,a] for s in (0,1) for a in (0,1) if O[s,a]!=0)
def moments(p,path,left=20,right=40):
    a=np.load(path);I=np.eye(2)
    E=np.ones((1,1),complex);G=[];ones=[];means=[];gr=[];qs=[];ess=[];Bs=[]
    for j in range(right+1):
        A=a[f'arr_{j}']
        F=apply(E,A,I)
        if j>=left:
            rho=np.array([[np.trace(A[:,s,:].conj().T@(E@A[:,s2,:])) for s in (0,1)] for s2 in (0,1)])
            rho/=rho.trace()
            v=np.einsum('nij,ji->n',pauli,rho).real
            r=np.linalg.norm(v)
            g=(np.arctanh(r)/r)*v-np.arctanh(v[-1])*[0,0,1.] if False else np.arctanh(r)*v/r-np.arctanh(v[-1])*np.array([0,0,1.])
            O=np.einsum('i,ijk->jk',g,pauli)
            Delta=h(v[-1])-h(r)
            row=[np.trace(apply(Z,A,O)).real for Z in G]
            G=[apply(Z,A,I) for Z in G]
            G.append(apply(E,A,O))
            row.append(np.dot(g,g));Bs.append(row)
            ones.append(Delta);means.append(np.dot(v,g));gr.append(np.linalg.norm(g));qs.append(2*np.arctanh(r)/r);ess.append(v)
        E=F
    norm=E.trace().real;M=len(Bs)
    V=np.zeros((M,M))
    for j,row in enumerate(Bs):
        V[j,:j]=np.array(row[:j])/norm;V[:j,j]=V[j,:j]
        V[j,j]=row[j]
    means=np.array(means);V-=np.outer(means,means)
    return np.array(ones),means,np.array(gr),np.array(qs),V,np.array(ess)
def bound(A,B,ind,w,eA,eB):
    w=np.array(w)/sum(w);c,m,g,f,V,v=A
    a=c[ind]@w + 2*eA*np.sqrt(max(0,w@V[np.ix_(ind,ind)]@w)) +eA**2*((g[ind]-m[ind]+f[ind])@w)
    c,m,g,f,V,v=B
    b=c[ind]@w -2*eB*np.sqrt(max(0,w@V[np.ix_(ind,ind)]@w))-eB**2*((g[ind]+m[ind])@w)
    return a-b
def get(t=120,left=20,right=40):
    snap=lambda p: here.parent/'work24'/f'checkpoint_{p}_{t}.npz'
    return moments(2,snap(2),left,right),moments(1,snap(1),left,right)
if __name__=='__main__':
    t=120;l=20;r=42;A,B=get(t,l,r)
    print('grad gap and sds')
    for j in range(r-l+1):print(j+l,*(round(x,5) for x in (A[0][j]-B[0][j],A[-2][j,j]**.5,B[-2][j,j]**.5)),flush=True)
    for lo in range(23,31):
        cand=[]
        for hi in range(lo,r+1):
            ind=np.arange(lo-l,hi-l+1)
            cand.append((bound(A,B,ind,np.ones(len(ind)),.069,.035),hi))
        print('minuniform',lo,min(cand))
