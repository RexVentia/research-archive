"""Small exact matrix representations in floating point, no asymptotic fits."""
from pathlib import Path
import numpy as np, json
from scipy.linalg import expm
I=np.eye(2,dtype=complex);Z=np.diag([1.,-1.])
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]])
rng=np.random.default_rng(42010)
def basis(theta):
    z=np.exp(1j*theta)
    return np.array([[1,1],[z,-z]],complex)/np.sqrt(2)
def kron(items):
    a=np.ones((1,1),complex)
    for u in items:a=np.kron(a,u)
    return a
def main():
    # Compare a noncommuting equatorial prefix and one tilted prefix.
    angles=rng.uniform(-3,3,5)
    def prod(x,z):
        a=I
        for j,t in enumerate(angles):
            h=z if j==2 else 0.
            v=(np.cos(t)*X+np.sin(t)*Y)*np.sqrt(1-h*h)+h*Z
            a=a@expm(.5j*x*(j+1)/15*(I-v))
        return a
    def error(x,z):return np.linalg.norm(np.exp(-1j*x)*prod(-x.conjugate(),z).conj().T@Z@prod(x,z)-Z,2)
    for x in (.9,-1.2,1.2+.45j,1j):
        assert error(x,0.)<1.e-12
        assert error(x,.3)>.01
    worst=0.;count=0
    for n in (3,4,5,6):
        d=2**n;eye=np.eye(2*d)
        x=np.arange(2*d)
        aux=np.kron(Z,np.eye(d))
        for q in (.23,.86,.995):
            V=eye
            for j in range(n):
                b=n-j-1
                perm=x^((((x>>n)^(x>>b))&1)*((1<<n)+(1<<b)))
                V=V@(q*eye+(1-q)*eye[perm])
            for wall in (False,True):
                ang=np.zeros(n) if wall else rng.uniform(-3,3,n)
                B=np.kron(I,kron([basis(t) for t in ang]))
                A=B.conj().T@V@B
                W=np.zeros_like(A);scores=[];balance=[]
                for r in range(d):
                    bits=[(r>>(n-j-1))&1 for j in range(n)]
                    scores.append(sum(t!=u for t,u in zip(bits,bits[1:])) if wall else sum(bits))
                    balance.append(min(sum(bits),n-sum(bits)))
                    P=I
                    for j,t in enumerate(ang):
                        b=basis(t)[:,bits[j] if wall else 0]
                        P=P@(q*I+(1-q)*np.outer(b,b.conj()))
                    ind=[r,r+d]
                    W[np.ix_(ind,ind)]=P
                assert np.linalg.norm(W.conj().T@aux@W-q**n*aux)<1.e-12
                for m in (0,1,2):
                    idx=np.tile(np.array(scores)<=m,2)
                    scale=(1-q)*np.sqrt(n*(m+1))
                    # Full norm on the subspace permits coherent superpositions.
                    for E in (A-W,(A-W).conj().T):
                        err=np.linalg.norm(E[:,idx],2)
                        assert err<=6*scale
                        worst=max(worst,err/scale)
                    D=(1-q)/(1+q)*eye+(2*q)/(1+q)*aux
                    assert np.linalg.norm((A.conj().T@D@A)[:,idx],2)<=q**n+12*scale+2*(1-q)
                    if wall:
                        both=idx & np.tile(np.array(balance)>=1,2)
                        if both.any():assert np.linalg.norm(A[:,both],2)<=q+6*scale
                    count+=1
    out=dict(seed=42010,complex_and_real_insertion_cases=4,subspace_cases=count,max_ratio=round(float(worst),8))
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
if __name__=='__main__':main()
