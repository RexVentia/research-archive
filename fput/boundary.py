"""Exact von Neumann U(1) asymmetry after switching on a single end bond."""
import numpy as np
from scipy.linalg import eigh_tridiagonal, expm
from scipy.optimize import brentq
from scipy.special import jv, xlogy

STATES = ((.9,.3),(.5,.35))  # A and B: excitation probability and real coherence
MIRROR = (.1,.3)  # same input asymmetry and coherence as A

def binary_entropy(z):
    z=np.clip(z,0,1)
    return -xlogy(z,z)-xlogy(1-z,1-z)

def asym(x, state):
    p,coh=state
    x=np.clip(np.asarray(x),0,1)
    det=np.maximum(x*(p-abs(coh)**2-p*p*x),0)
    # Avoid cancellation near the vacuum.
    small=2*det/(1+np.sqrt(np.maximum(0,1-4*det)))
    return binary_entropy(p*x)-binary_entropy(small)

def difference(x,a=STATES[0]):
    return asym(x,a)-asym(x,STATES[1])

def retention(ell,t):
    if t == 0: return 1.
    j=np.arange(1,ell+1)
    amp=j*jv(j,2*t)/t
    return float(amp@amp)

def crossing(ell,a=STATES[0]):
    # Bracket the first sign change with a fine time mesh.
    root=brentq(lambda x: difference(x,a),1.e-8,1.)
    end=3.*ell+8
    grid=np.arange(0,end,.05)
    for l,r in zip(grid,grid[1:]):
        if retention(ell,r) < root:
            return brentq(lambda t: retention(ell,t)-root,l,r)
    raise RuntimeError('no bracket')

def cumulative_velocity(s):
    return 2/np.pi*(np.arcsin(s)-s*np.sqrt(1-s*s))

def finite_end_check():
    # Independent finite-chain propagation in the one-excitation sector.
    n=400
    val,vec=eigh_tridiagonal(np.zeros(n),-np.ones(n-1))
    worst=0.
    for t in (.16,1.,3.5,11.,22.,50.,90.):
        amp=vec@(np.exp(-1j*val*t)*vec[0,:])
        for ell in (1,4,12,32,64):
            worst=max(worst,abs(np.vdot(amp[:ell],amp[:ell]).real-retention(ell,t)))
    return worst

def full_spin_check():
    # Direct spin Hamiltonian, full density matrix, partial trace, charge dephasing.
    L=6
    dim=2**L
    X=np.array([[0.,1.],[1.,0.]])
    Y=np.array([[0.,-1j],[1j,0.]])
    H=np.zeros((dim,dim),complex)
    for b in range(L-1):
        for op in (X,Y):
            term=np.array([[1.]])
            for site in range(L):
                term=np.kron(term,op if site in (b,b+1) else np.eye(2))
            H-=.5*term
    values,vec=eigh_tridiagonal(np.zeros(L),-np.ones(L-1))
    def entropy(mat):
        lam=np.clip(np.linalg.eigvalsh(mat),0,1)
        return -np.sum(xlogy(lam,lam))
    worst=0.
    for t in (0.,.3,.8,1.5,3.2):
        U=expm(-1j*t*H)
        g=vec@(np.exp(-1j*t*values)*vec[0,:])
        for (p,c) in (*STATES,MIRROR):
            vacuum=np.zeros((dim//2,dim//2))
            vacuum[0,0]=1
            rho=np.kron([[1-p,c],[c,p]],vacuum)
            rho=U@rho@U.conj().T
            for ell in (1,2,4):
                a,b=2**ell,2**(L-ell)
                red=np.trace(rho.reshape(a,b,a,b),axis1=1,axis2=3)
                q=np.array([idx.bit_count() for idx in range(a)])
                redq=red*(q[:,None]==q[None,:])
                direct=entropy(redq)-entropy(red)
                model=asym(np.vdot(g[:ell],g[:ell]).real,(p,c))
                worst=max(worst,abs(direct-model))
    return worst

if __name__=='__main__':
    for label,a in [('A',STATES[0]),('A_mirror',MIRROR)]:
        r=brentq(lambda x:difference(x,a),1.e-8,1)
        velocity=brentq(lambda s:cumulative_velocity(s)-r,0,1)
        print(label,'threshold',r,'asym',asym(r,a),'v/2J',velocity,'Jt/ell',.5/velocity,flush=True)
        for x in (1.,.5,.1,.01,.001):
            print('x',x,*(f'{asym(x,s):.8g}' for s in (a,STATES[1])))
        for ell in (1,2,4,8,16,32,64,128):
            t=crossing(ell,a)
            print('ell',ell,'Jt',f'{t:.8f}','Jt/ell',f'{t/ell:.6f}',flush=True)
    print('independent finite-chain kernel error',finite_end_check())
    print('full spin partial trace error',full_spin_check())
