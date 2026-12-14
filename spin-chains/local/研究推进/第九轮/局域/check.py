"""Finite algebra checks for the coherent embedding and the two ordered paths."""
from pathlib import Path
from math import comb,pi
import json
import numpy as np
I=np.eye(2,dtype=complex)
X,Y,Z=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
axes=np.array([X,Y,Z])
def err(a,b):
    v=float(np.max(np.abs(a-b)))
    assert v<2.e-11,v
    return v
def coherent(n):
    # spin s=n/2 in a block h=n+2, basis index counts down spins.
    h=n+2;s=n/2
    x,w=np.polynomial.legendre.leggauss(n+6)
    m=2*n+11
    z=np.repeat(x,m)
    phi=np.tile(np.arange(m)*2*pi/m,len(x))
    vec=np.stack([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z],axis=-1)
    norm=np.sqrt((n+1)*np.repeat(w,m)/(2*m))
    up=np.sqrt((1+z)/2)
    down=np.exp(-1j*phi)*np.sqrt((1-z)/2)
    U=np.stack([norm*comb(n,j)**.5*up**(n-j)*down**j for j in range(n+1)],axis=1)
    Jp=np.diag(np.sqrt(np.arange(1,n+1)*np.arange(n,0,-1)),1)
    J=[(Jp+Jp.T)/2,(Jp-Jp.T)/(2j),np.diag(s-np.arange(n+1))]
    eye=np.eye(n+1)
    bounds=[err(U.conj().T@U,eye)]
    E=0
    for k,j in enumerate(J):
        V=vec[:,k,None]*U
        bounds.append(err(U.conj().T@V,j/(s+1)))
        D=2/h*(U@j-s*V)
        E=E+D.conj().T@D
    bounds.append(err(E,4*s/h**2*eye))
    return max(bounds)
def fac(v,h,k,R):
    a=k*h/(2*R)
    d=np.linalg.norm(v)
    return np.exp(1j*a)*(np.cos(a*d)*I-1j*(a if d==0 else np.sin(a*d)/d)*np.einsum("i,ijk->jk",v,axes))
def prod(A):
    U=I
    for P in A:U=U@P
    return U
def word(rng):
    R=17
    v=rng.uniform(-1,1,(11,3))
    v[::2,2]=rng.uniform(.7,1,6)
    v=v/np.maximum(1,np.linalg.norm(v,axis=1))[:,None]
    h=rng.integers(1,5,len(v))
    k=rng.uniform(.5,.75)
    bad=np.flatnonzero(v[:,2]<.5)
    vd=v*[0,0,1]
    A=[fac(r,j,k,R) for r,j in zip(v,h)]
    D=[fac(r,j,k,R) for r,j in zip(vd,h)]
    C=X*.8+Z*.6
    bounds=[err((prod(D[::-1])@C@prod(D))[1,0],.8*np.exp(1j*k*h.sum()/R))]
    mixed=A.copy()
    for j in bad:mixed[j]=D[j]
    delta=0
    for mask in range(1<<len(bad)):
        left=mixed.copy();right=D.copy()
        for i,j in enumerate(bad):
            left[j]=right[j]=D[j]-I if (mask>>i)&1 else I
        delta+=prod(left)-prod(right)
    bounds.append(err(delta,prod(mixed)-prod(D)))
    good=np.flatnonzero(v[:,2]>=.5)
    gamma=np.sum(h[good]*(np.linalg.norm(v[good],axis=1)-v[good,2]))/(2*R)
    def col(x):
        phase=np.exp(-1j*x*np.sum(h[good]*(1-np.linalg.norm(v[good],axis=1)))/(2*R))
        return phase*prod(fac(v[j],h[j],x,R) for j in good)[:,0]
    dx=1e-3
    deriv=(8*(col(dx)-col(-dx))-(col(2*dx)-col(-2*dx)))/(12*dx)
    bounds.append(err(deriv[0],1j*gamma))
    x,w=np.polynomial.legendre.leggauss(32)
    piece=sum(b/8*np.linalg.norm(col(a/8+.625)-I[:,0])**2/(a/8+.625)**2 for a,b in zip(x,w))
    assert piece<=2*pi*gamma+1e-12
    return max(bounds)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    rng=np.random.default_rng(90621)
    a=max(coherent(i) for i in range(15))
    b=max(word(rng) for _ in range(64))
    out={'twice_spin':[0,14],'words':64,'seed':90621,'coherent_error_below':1e-11,
         'matrix_error_below':2e-11,'partial_poisson_bound':'passed'}
    assert a<out['coherent_error_below'] and b<out['matrix_error_below']
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(out)
