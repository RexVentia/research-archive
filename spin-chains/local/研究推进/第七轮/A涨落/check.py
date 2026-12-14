"""Small finite checks for the transfer and current arguments. No evolution truncation."""
import os,json
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
from scipy.linalg import expm,eigvalsh
D=Path(__file__).resolve().parent
I=np.eye
Z=np.diag([1.,-1.]);X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
a=np.array([1.,1.])/np.sqrt(2);b=Z@a
checks={}
def err(k,x,tol=3e-11):
    v=float(np.max(np.abs(x)))
    assert v<tol,(k,v)
    checks[k]=max(checks.get(k,0.),v)
def site(n,j,x):return np.kron(np.kron(I(2**j),x),I(2**(n-j-1)))
def swap(n,i,j):
    p=np.arange(2**n).reshape([2]*n).swapaxes(i,j).ravel()
    return I(2**n)[p]
def h(n,i,j):return (I(2**n)-swap(n,i,j))/2
def transfer(n,u):
    m=np.kron((I(2)+2*u*Z)/(1+2*u),I(2**n))
    for j in range(n):
        L=(u*I(2**(n+1))+swap(n+1,0,j+1))/(1+u)
        m=L@m@L
    A,B=[np.kron(v[:,None],I(2**n)) for v in (a,b)]
    return A.T@m@A,B.T@m@A,B.T@m@B
def current(n,i,j):
    return (site(n,i,X)@site(n,j,Y)-site(n,i,Y)@site(n,j,X))/2
def test(n):
    d=2**n
    K=(I(d)-site(n,0,Z))/2+sum(h(n,j,j+1) for j in range(n-1))
    tris=[]
    for j in range(n-2):
        H=current(n,j,j+1)+current(n,j+1,j+2)-current(n,j,j+2)
        S=I(d)-(2/3)*(h(n,j,j+1)+h(n,j,j+2)+h(n,j+1,j+2))
        err('triangle_annihilates_sym',H@S)
    w=np.arange(1,n+1,dtype=float)**2;w/=w.sum()
    M=sum(w[j]*site(n,j,Z) for j in range(n))
    U=sum((w[j]-w[j+1])*current(n,j,j+1) for j in range(n-1))
    for k in range(1,5):
        V=np.linalg.matrix_power(M,k)
        err('moment_derivative',1j*(K@V-V@K)-sum(np.linalg.matrix_power(M,l)@U@np.linalg.matrix_power(M,k-1-l) for l in range(k)))
    for u in (.5,2.,8.):
        A,C,B=transfer(n,u)
        A1,C1,B1=transfer(n+1,u)
        q=u/(1+u);p=1-q
        J=lambda v:np.kron(I(d),v[:,None])
        err('strong_aa_recursion',A1@J(a)-J(a)@A-p*J(b)@C)
        # Check one step of the smooth-cutoff argument in the tilted number basis.
        N=sum((I(d)-site(n,j,X))/2 for j in range(n))
        lam,V=np.linalg.eigh(N)
        hD=(V*np.sqrt(1+lam))@V.T
        Xu=np.sqrt(1+2*u)*A
        err('three_diagonal',np.where(abs(lam[:,None]-lam[None,:])>1.5,V.T@Xu@V,0.))
        comm=hD@Xu-Xu@hD
        assert np.linalg.norm(comm,2)<12
        z=.7j
        Q=expm(z*Xu)
        assert np.linalg.norm(hD@Q-Q@hD,2)<=abs(z)*np.linalg.norm(comm,2)+1e-12
        err('strong_bb_recursion',B1@J(a)-J(a)@(q*q*B+p*p*A)-p*J(b)@C)
        err('strong_ba_recursion',C1@J(a)-q*J(a)@C)
        E,F,G=transfer(n,u+1)
        err('transfer_commutator',(A+B)@(E+G)-(E+G)@(A+B))
        err('energy_commutator',(A+B)@K-K@(A+B))
        # Full finite exponential operator inequality, two separated blocks when possible.
        for m in (2,3):
            if m>n:continue
            H=sum(h(n,i,j)*8/m**2 for l in range(0,n-m+1,m+int(n>4)) for i in range(l,l+m) for j in range(i+1,l+m))
            k=(2+2/m)*(1+u)**2/(m*u)*(1+2*(m-1)/(1+u))**2
            err('positive_part_max_eigenvalue_excess',max(0.,eigvalsh(A@expm(H/(2*k+4))@A)[-1]-1))
    # Contraction alone would not control the exponent. Simulate a full reverse pass on arbitrary auxiliary inputs.
    for m in [2]:
        H=sum(h(n+1,i+1,j+1)*8/m**2 for l in range(0,n-m+1,m) for i in range(l,l+m) for j in range(i+1,l+m))
        for u in (.25,2,4):
            W=I(2*d)
            for j in range(n):W=((u*I(2*d)+swap(n+1,0,j+1))/(1+u))@W
            k=(2+2/m)*(1+u)**2/(m*u)*(1+2*(m-1)/(1+u))**2
            err('reverse_pass',max(0.,eigvalsh(W.T@expm(H/(2*k+4))@W)[-1]-1))
if __name__=='__main__':
    for n in range(2,7):test(n)
    out=dict(lengths=list(range(2,7)),max_abs_residual=checks)
    (D/'checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
