"""Screen the overlap of conserved transfer observables with a local entropy gradient."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent
OLD=HERE.parents[1]/'第二轮/续算'
P=np.eye(4).reshape(2,2,2,2).transpose(1,0,2,3).reshape(4,4)
X,Y,Z=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
I=np.eye(2)

def tensors(pnum):
    with np.load(OLD/f'high_{pnum}_138.25.npz') as z:
        return [z[f'site_{j}'] for j in range(114)]

def env(x,b,a):
    return np.array([[b[:,i,:].conj().T@x@a[:,j,:] for j in range(2)] for i in range(2)])

def grad(t,d):
    x=np.ones((1,1));right=np.ones((1,1))
    for b in t[:d]:
        x=env(x,b,b).trace(axis1=0,axis2=1)
    for b in t[:d:-1]:
        right=sum(b[:,i,:]@right@b[:,i,:].conj().T for i in range(2))
    rho=np.einsum('ijab,ba->ji',env(x,t[d],t[d]),right)
    rho/=rho.trace()
    r=np.einsum('kij,ji->k',[X,Y,Z],rho).real
    v=np.arctanh(np.linalg.norm(r))*r/np.linalg.norm(r)
    v[2]-=np.arctanh(r[2])
    return np.einsum('k,kij->ij',v,[X,Y,Z])-v@r*I,np.sqrt(v@v-(v@r)**2),r

def product(p):
    return np.sqrt([1-p,p])

def read(t,u,d,O,p,closed=True):
    L=(u*np.eye(4)+P)/(1+u)
    # M -> L (M x I) L, slots a,b output aux, c,d input aux, i,j spins
    L=L.reshape(2,2,2,2)
    g=np.einsum('aick,dkbj->abcdij',L,L).reshape(4,4,2,2)
    k=(I+2*u*Z)/(1+2*u)
    x=k.reshape(4,1,1)
    for j,b in enumerate(t):
        bra=np.einsum('ij,ajb->aib',O,b) if j==d else b
        y=np.stack([env(xx,bra,b) for xx in x])
        x=(g.reshape(4,-1)@y.reshape(16,-1)).reshape(4,b.shape[2],b.shape[2])
    return np.trace(x[:,:,0].reshape(2,2)@(I/2 if closed else np.outer(product(p),product(p))))

if __name__=='__main__':
    for pn in (2,1):
        t=tensors(pn)
        o,s,r=grad(t,29)
        print(pn,r,s,flush=True)
        for u in [.125,.5,1,2,4,8,12,20,30,50,100,1j,2j,4j,8j,12j,20j]:
            m=(1+2*u*(1-pn/2))/(1+2*u)
            sd=abs(2*u/(1+2*u))*np.sqrt(4*(pn/4)*(1-pn/4)/(1+2*u.real))
            cov=read(t,u,29,o,pn/4,False)/sd/s
            print(u,cov,flush=True)
