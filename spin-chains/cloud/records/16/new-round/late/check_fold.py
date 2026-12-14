"""Direct dense-matrix verification on three rungs."""
from itertools import product
from math import sqrt
import numpy as np
from scipy.linalg import expm
N=3
def perm(n,j,k):
    dim=1<<n;m=np.zeros((dim,dim))
    for x in range(dim):
        y=x^((1<<j)|(1<<k)) if ((x>>j)^(x>>k))&1 else x
        m[y,x]=1
    return m
I=np.eye(1<<(2*N));W=np.zeros((len(I),1<<N))
for x in range(1<<N):
    y=0
    for j in range(N):
        bit=(x>>j)&1
        y|=bit<<(2*j)
        y|=(1-bit)<<(2*j+1)
    W[y,x]=1
Kf=(I-perm(2*N,0,1))/2; Ka=Kf.copy()
for j in range(N-1):
    R=(I-perm(2*N,2*j,2*j+2))/2;L=(I-perm(2*N,2*j+1,2*j+3))/2
    Kf+=R+L-2*R@L;Ka+=R+L
Il=np.eye(1<<N)
X0=Il[:,np.arange(1<<N)^1]
K=(Il-X0)/2+sum((Il-perm(N,j,j+1))/2 for j in range(N-1))
assert np.max(abs(Kf@W-W@K))<1e-14
D=W[:,0]
assert abs(np.linalg.norm((Kf@Kf-Ka@Ka)@D)-.5)<1e-14
p=.25
v=np.array([(sqrt(1-p)+sqrt(p))/sqrt(2),(sqrt(1-p)-sqrt(p))/sqrt(2)])
z=W@np.kron(v,np.kron(v,v))
assert abs(z@(Ka-Kf)@z/(2*(N-1))-1/16)<1e-13
for t in (.01,.02,.05):
    err=np.linalg.norm((expm(-1j*t*Kf)-expm(-1j*t*Ka))@D)
    print(t,err/t**2)
