"""Joint pure-state fidelity and single-copy spatial covariance enclosure for the scalar L."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import sys, math, csv, itertools
import numpy as np
import verify as v
D=10**7
PAULI=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1.,-1.])]
def st(t,p,s=None,r=None):
    if s is None:s=v.S
    if r is None:r=v.R
    z=np.load(v.HERE/f'state_{p}_{v.N}_{s}_{r}_{t}.npz')
    return [z[f'arr_{i}'] for i in range(v.N)]
def obs(a,ops):
    env=np.ones((1,1),complex)
    for d,site in enumerate(a[:max(ops)+1]):
        x=[site[:,i,:] for i in range(2)]; o=ops.get(d,None)
        if o is None:env=x[0].conj().T@(env@x[0])+x[1].conj().T@(env@x[1])
        else:env=sum(o[i,j]*x[i].conj().T@(env@x[j]) for i in range(2) for j in range(2))
    return np.trace(env).real
def fround(x):return F(int(round(x*D)),D)
def root(x):return v.c.sqrtb(max(F(0),x))[1]
def lin_mat(C,x):
    return sum(x[i]*x[j]*C[i][j] for i in range(len(x)) for j in range(len(x)))
def exact_matrix_spectral_bound(A,unc):
    # A = symmetric runtime proposal in exact rationals, true matrix differs entrywise by unc.
    from sympy import Matrix,Rational
    M=Matrix(A)
    boxes=M.charpoly().as_poly().intervals(eps=Rational(1,10**8))
    return max(F(b) for (a,b),m in boxes)+len(A)*unc
def build(t,p,ds,E,s=None,r=None):
    a=st(t,p,s,r)
    mass=obs(a,{0:np.eye(2)})
    assert 0.98<mass<1.02
    # Round components to the nearest 1e-7, after exact outward observation error below.
    q=[]
    for d in ds:
        components=[fround(obs(a,{d:W})/mass) for W in PAULI]
        if p==1:components[2]=F(0)
        q.append(components)
    q2=[sum(a*a for a in row) for row in q]
    Q=max(root(x) for x in q2)
    assert Q<1
    Os=[sum(float(z)*w for z,w in zip(row,PAULI)) for row in q]
    n=len(ds)
    cov=[[F() for j in ds] for i in ds]
    for i in range(n):
        for j in range(i+1):
            product=q2[i] if i==j else fround(obs(a,{ds[i]:Os[i],ds[j]:Os[j]})/mass)
            cov[i][j]=cov[j][i]=product-q2[i]*q2[j]
    # A compact export of the actually contracted single- and two-site data.
    dest=v.HERE/f'cov_{p}_{s or v.S}_{r or v.R}_{t}.csv'
    with dest.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['site_i','site_j','q_x_i','q_y_i','q_z_i','O_i_O_j_center'])
        for i,di in enumerate(ds):
            for j,dj in enumerate(ds[:i+1]):
                w.writerow([di,dj,*map(str,q[i]),str(cov[i][j]+q2[i]*q2[j])])
    return enclosure(q2,cov,E)
def enclosure(q2,cov,E):
    n=len(q2)
    Q=max(root(x) for x in q2)
    assert Q<1
    # epsilon=2e-5 Euclidean difference between exact approximate Bloch vector and q;
    # product observable values (each factor norm<1) accurate to 1e-5.
    e=F(2,10**5)
    ce=F(1,10**5)+2*Q*e
    # If z_i=q_i·r_i and q_i^2 the center then |z_i z_j-q_i²q_j²|<=2Qe as both in [-1,1].
    dif=[[cov[i+1][j+1]-cov[i+1][j]-cov[i][j+1]+cov[i][j] for j in range(n-1)] for i in range(n-1)]
    lam=exact_matrix_spectral_bound(dif,4*ce)
    eta=E*E*Q+Q*e/2+(2*E+e)**2/4
    return q2,cov,ce,eta,lam
def verify(t,dt=F(0),base_radii=None,s=None,r=None):
    ds=v.shell(F(t));n=len(ds);k=F(10*(n-1)*(2*n-1),6*n)
    aa,bb=v.load(2),v.load(1)
    if base_radii is None:base_radii=[v.c.radius(d[t],v.N,v.S) for d in (aa,bb)]
    Es=[e+dt*z for e,z in zip(base_radii,(F(1,2),root(F(3,16))))]
    zz=[build(t,p,ds,E,s,r) for p,E in zip((2,1),Es)]
    m=[(b-a)/4 for a,b in zip(zz[0][0],zz[1][0])]
    grad=[y-x for x,y in zip(m,m[1:])]
    linear=[F(1,n)+2*k*((grad[j] if j<n-1 else 0)-(grad[j-1] if j else 0)) for j in range(n)]
    L=sum(m)/n-F(1,40)-k*sum(x*x for x in grad)
    norm1=sum(abs(x) for x in linear)
    error_linear=sum(E*root(lin_mat(C,linear)+ce*norm1**2)+eta*norm1 for E,(_,C,ce,eta,lam) in zip(Es,zz))
    error_grad=sum(E*root(lam)+eta*2*root(F(n-1)) for E,(_,C,ce,eta,lam) in zip(Es,zz))
    return [t,str(dt),ds[0],ds[-1],v.b.outward(L,False),v.b.outward(error_linear,True),v.b.outward(k*error_grad**2,True),v.b.outward(L-error_linear-k*error_grad**2,False)]
if __name__=='__main__':
    for x in sys.argv[1:]:print(verify(int(x)),flush=True)
