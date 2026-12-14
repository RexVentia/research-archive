"""Finite matrix tests for the localization argument. No asymptotic fit."""
import json, math
from pathlib import Path
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
def swap(n,i,j):
    x=np.arange(2**n)
    y=x^((((x>>i)^(x>>j))&1)*((1<<i)+(1<<j)))
    return np.eye(len(x))[y]
def z(n,i):
    return np.diag(1.-2*((np.arange(2**n)>>i)&1))
def one(n,u):
    s=np.sqrt(1+2*u);q=u/(1+u);w=s*(1-q)*q**np.arange(n)
    H=sum(w[i]*z(n,i) for i in range(n))
    I=np.eye(2**(n+1));Z=z(n+1,n)
    L=[q*I+(1-q)*swap(n+1,i,n) for i in range(n)]
    V=np.linalg.multi_dot(L)
    t=.83
    U=expm(1j*t*np.kron(np.eye(2),H))
    rot=lambda a:np.diag(np.exp(1j*t*a*np.diag(Z)))
    B=(I+2*u*Z)/(1+2*u)
    J=np.vstack([np.eye(2**n)]*2)/np.sqrt(2)
    X=s*J.T@V.T@B@V@J
    G=rot(-w[0])@L[0]
    for i in range(1,n):G=G@rot(w[i-1]-w[i])@L[i]
    err=norm(U@V@U.conj().T-G@rot(w[-1]))
    ratios=[];A=X
    for j in range(1,7):
        A=H@A-A@H
        ratios.append(norm(A,2)/(s*(4*w[0])**j))
    assert err<1e-11 and max(ratios)<=1+1e-12
    E=H-X
    for k in range(1,7):
        Y=np.linalg.matrix_power(H,k-1)@X
        A=E
        for j in range(k):
            Y+=math.comb(k-1,j)*A@np.linalg.matrix_power(H,k-1-j)
            A=H@A-A@H
        assert norm(Y-np.linalg.matrix_power(H,k))<1e-9
    return dict(n=n,u=u,rotation_error_below_1e_11=True,max_ratio=round(max(ratios),9))
def flux(n):
    I=np.eye(2**n)
    X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]])
    op=lambda A,i:np.kron(np.eye(2**(n-1-i)),np.kron(A,np.eye(2**i)))
    K=(I-z(n,0))/2+sum((I-swap(n,i,i+1))/2 for i in range(n-1))
    for a in (0.,.5):
        b=np.sqrt(1-a*a)
        S=[b*op(X,i)+a*z(n,i) for i in range(n)]
        F=[b*(op(Y,i)@z(n,i+1)-z(n,i)@op(Y,i+1))+a*(op(X,i)@op(Y,i+1)-op(Y,i)@op(X,i+1)) for i in range(n-1)]
        f=np.sin(np.arange(n))
        M=sum(f[i]*(I-S[i])/2 for i in range(n))
        current=sum((f[i]-f[i+1])*F[i] for i in range(n-1))/4
        assert norm(1j*(K@M-M@K)+current)<1e-12
    return True
if __name__=='__main__':
    out=dict(matrix=[one(n,u) for n in [3,5,6] for u in [2,7,35]],current=flux(5))
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS')
