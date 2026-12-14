"""Finite-dimensional checks for the two frequency filters. No asymptotic inference."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
import json
import numpy as np
from scipy.integrate import quad
from itertools import permutations
from math import pi,log
I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
def tensor(*xs):
    out=np.ones((1,1))
    for x in xs:out=np.kron(out,x)
    return out
def site(n,j,a):
    t=[I]*n;t[j]=a
    return tensor(*t)
def swap(n,i,j):
    return np.eye(2**n).reshape([2]*n+[-1]).swapaxes(i,j).reshape((2**n,)*2)
def Tmat():
    # Three spin linear mode; symmetric projector commutes with common rotations.
    ident=np.eye(8)
    Pi=sum(ident.reshape(2,2,2,8).transpose(p+(3,)).reshape(8,8)
           for p in permutations(range(3)))/6
    P=(ident-swap(3,0,2))/2
    T=sum((j-i)*(site(3,i,Y)@site(3,j,Z)-site(3,i,Z)@site(3,j,Y))
          for i in range(3) for j in range(i+1,3))/6
    c=.25
    A=P@T@Pi/np.sqrt(2*c)
    G=np.sqrt(c)*P
    assert np.linalg.norm(A.conj().T@A-Pi@(ident-tensor(X,X,I))@Pi)<1e-12
    assert np.linalg.norm(np.sqrt(8)*A.conj().T@G-2*Pi@T)<1e-12
    return A,G
def bump(x):
    y=np.maximum(1.-np.asarray(x)**2,1e-14)
    return np.exp(1.-1./y)
# Gauss quadrature of the overlap of two compact spectral masks.
nodes,weights=np.polynomial.legendre.leggauss(128)
norm=float(weights@bump(nodes)**2)
def corr(s):
    z=np.abs(np.asarray(s)).ravel()
    r=np.maximum(1-z/2,0)
    x=r[:,None]*nodes
    return (r*((bump(x-z[:,None]/2)*bump(x+z[:,None]/2))@weights)/norm).reshape(np.shape(s))
def rounded(x):return round(float(x),10)
def translation():
    # Independent time transform of the mask.
    # Parseval: autocorrelation(s) = int exp(i s t)|eta_hat(t)|^2 dt/(2 pi).
    t=np.linspace(0,110,2201)
    ft=np.cos(t[:,None]*nodes)@(weights*bump(nodes))
    for s in [0.,.13,.45,1.34,1.9,2.4]:
        y=ft*ft*np.cos(s*t)
        ans=(y.sum()-(y[0]+y[-1])/2)*.05/(pi*norm)
        assert abs(ans-corr(s))<3e-9,(ans,corr(s))
def calc(n,j):
    ident=np.eye(2**n)
    K=site(n,0,(I-Z)/2)
    K0=K.copy()
    for l in range(n-1):
        H=(ident-swap(n,l,l+1))/2
        K+=H
        if not j-1<=l<=j+2:K0+=H
    e,U=np.linalg.eigh(K);d,V=np.linalg.eigh(K0)
    c=U.T@np.full(2**n,2**(-n/2))
    A,G=[V.T@tensor(np.eye(2**j),o,np.eye(2**(n-j-3)))@U for o in Tmat()]
    k=j+.5;M=2**int(np.log2(k));delta=log(2*M)**3/M**2;lam=log(2*M)**(-.25)
    lo,hi=(k/2.05)**2,(k/1.85)**2
    diff=e[:,None]-e
    F=(hi-lo)*np.exp(.5j*(lo+hi)*diff)*np.sinc((hi-lo)*diff/(2*pi))
    eta=corr(diff/delta)
    th=bump((e[None,:]-d[:,None])/lam)
    assert not np.any(eta[np.abs(diff)>=2*delta]) and not np.any(th[np.abs(e[None,:]-d[:,None])>=lam])
    def inner(B,C,band):
        v=(F*band)*((B*c).conj().T@(C*c))
        return v.sum()
    unfiltered=inner(G,G,1)
    masks=[1.,eta]
    flows=[rounded(np.sqrt(8)*inner(A,G,g).real) for g in masks]
    flows.append(rounded(np.sqrt(8)*inner(A,G*th,eta).real))
    ge=inner(G*th,G*th,eta)
    ae=inner(A,A,eta)
    assert ge.real>=-1e-12 and abs(inner(A,G*th,eta))**2<=(ae*ge).real+1e-12
    # Smooth two-channel partition on the finite spectrum.
    angle=.5*pi*bump((e-.5)/.55)
    partitions=[np.sin(angle),np.cos(angle)]
    assert abs(sum(np.linalg.norm(p*c)**2 for p in partitions)-1)<1e-12
    conditional=[]
    for p in partitions:
        energy=inner(G*th*p,G*th*p,eta)
        assert energy.real>=-1e-12
        conditional.append([rounded(np.linalg.norm(p*c)**2),rounded(energy.real)])
    # Independent midpoint propagation without frequency cut.
    t=lo+(np.arange(800)+.5)*(hi-lo)/800
    y=G@(c[:,None]*np.exp(-1j*e[:,None]*t))
    assert abs(np.linalg.norm(y)**2/800*(hi-lo)-unfiltered)<5e-7
    return dict(n=n,j=j,raw_energy=rounded(unfiltered.real),narrow_energy=rounded(ge.real),
                cross_before_after_first_after_both=flows,partition_probability_and_energy=conditional)
def prefix_checks():
    # Exact recursion and determinant on two auxiliary rows. Site 0 here denotes
    # the auxiliary slot; the other slots are the physical prefix.
    worst=0.
    count=0
    op=lambda x:np.linalg.norm(x,2)
    for n in [2,3,4,5]:
        eye=np.eye(2**(n+1))
        for q in [.52,.87,.97]:
            delta=1-q
            u=q/delta
            m=tensor((I+2*u*Z)/(1+2*u),np.eye(2**n))
            def coeff(m):
                return [np.einsum('ab,bcad->cd',s,m.reshape(2,2**n,2,2**n))/2 for s in [I,X,Y,Z]]
            a,*b=coeff(m)
            for j in range(n):
                L=q*eye+delta*swap(n+1,0,j+1)
                m=L@m@L
                c,*g=coeff(m)
                spin=[site(n,j,z) for z in [X,Y,Z]]
                h=sum(x@y for x,y in zip(b,spin))
                worst=max(worst,op(c-(q+delta**2)*a-delta*h))
                for v,w,t in zip(b,g,spin):worst=max(worst,op(w-q*v-q*delta*a@t))
                old=a@a-sum(v@v for v in b);new=c@c-sum(v@v for v in g)
                rem=(2*q+delta**2-3*q*q)*a@a+a@h+h@a+h@h
                worst=max(worst,op(new-q*q*old-delta**2*rem))
                assert max(op(x@y-y@x) for x in [c,*g] for y in [c,*g])<=8*(j+1)*delta**2+1e-12
                count+=1
                a,b=c,g
    assert worst<1e-12
    return dict(prefix_steps=count,recursion_and_determinant_error_below_1e_12=True,commutator_bound=True)
if __name__=='__main__':
    translation()
    rows=[calc(7,2),calc(8,3),calc(8,4)]
    out=dict(prefix=prefix_checks(),unconditional_lower=rounded(log(2.05/1.85)/(2*pi)),finite_chain=rows)
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print(out)
