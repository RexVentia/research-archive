"""Finite-time shift Gram calibration for unitary interpolation of one- and two-copy probabilities."""
import csv,math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'next-distance'))
from check import tail
from accuracy_budget import sqrtlo
def sqrtup(x):return sqrtlo(x)+F(1,10**14)
N=13
M=100
GRID=10**16
def up(x,scale=GRID): return F(-((-x*scale).__floor__()),scale)
def down(x,scale=GRID): return F((x*scale).__floor__(),scale)
@lru_cache(None)
def coefficients(p):
    ix=np.arange(1<<N);w=np.array([p**int(i).bit_count()*(4-p)**(N-int(i).bit_count()) for i in ix],dtype=object)
    pm=[ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j)) for j in range(N-1)]
    v=np.ones(len(ix),dtype=object); a=[]
    for j in range(M+1):
        a.append(F(int(w@v),4**N*2**j*math.factorial(j))*(-1)**(j//2))
        q=(2*(ix&1)-N)*v
        for k in pm:q+=v-v[k]
        v=q
    return a
@lru_cache(None)
def charsq(p,t):
    t=abs(t)
    if not t:return F(1),F(1)
    a=coefficients(p);D=t*t
    def horner(xs):
        y=F(0)
        for x in reversed(xs):y=x+D*y
        return y
    f=horner(a[::2])**2+(t*horner(a[1::2]))**2
    # On the finite N chain, spectrum of K−N/2 lies in [−N/2,N/2].
    # χ∞(t)=<ψ∞(−t/2),ψ∞(t/2)>, so use twice the state truncation radius at half-time.
    err=(N*t/2)**(M+1)/math.factorial(M+1)+2*tail(N,t/2,F(p,4))
    assert err<F(1,4)
    de=2*err+err*err
    return max(0,down(f-de)), min(1,up(f+de))
def squared_kernel(p,t,copies):
    a,b=charsq(p,t)
    return a**copies,b**copies
def make(p,n,alpha,copies,shift=0):
    nodes=list(range(1-n//2-shift,n//2+1-shift));times=[F(x,2) for x in nodes]
    center=F(alpha,2);ts=[center,*times]
    gamma=[[squared_kernel(p,x-y,copies) for y in ts] for x in ts]
    A=np.array([[float((u+v)/2) for u,v in row] for row in gamma])
    # least squares projection of target density to neighboring density matrices
    Afit=A[1:,1:].copy()+np.eye(n)*2e-7
    fit=np.linalg.solve(np.block([[Afit,np.ones((n,1))],[np.ones((1,n)),np.zeros((1,1))]]),np.r_[A[0,1:],1])[:-1]
    w=[F(round(x*10**7),10**7) for x in fit];w[n//2]+=1-sum(w)
    v=[F(1)]+[-x for x in w];norm2=sum(max(v[i]*v[j]*a,v[i]*v[j]*b) for i,row in enumerate(gamma) for j,(a,b) in enumerate(row))
    err=sqrtup((n+1)*max(0,norm2))/2
    return w,err
if __name__=='__main__':
    for p in (1,2):
        for copies in (1,2):
            for n in (4,6,8):
                w,e=make(p,n,F(1,2),copies);print(p,copies,n,float(e),float(sum(map(abs,w))),flush=True)
