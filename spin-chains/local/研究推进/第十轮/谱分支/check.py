"""Finite identities used in the spectral-branch argument. No fitted time data."""
import json
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
import numpy as np
def matrices(M):
    s=M/2
    r=np.arange(M+1)
    P=np.diag(np.sqrt(r[1:]*(M-r[1:]+1)),1)
    Z=np.diag(s-r)
    vals,V=np.linalg.eigh((P+P.T)/2)
    v=V[:,np.argmin(abs(vals+.5))]
    v*=np.sign(v[0])
    assert abs(v[0]**2-comb(M,M//2)/2**M)<1.e-12
    return [[Z/s,P.T/s],[P/s,-Z/s]],v
def entry(A,v,x,y,n):
    a=np.eye(len(v))[:,0]
    for i in range(n-1,-1,-1):a=A[(y>>i)&1][(x>>i)&1]@a
    return v@a*(-1)**y.bit_count()
def check_spin(M):
    A,v=matrices(M);n=5;d=2**n;I=np.eye(d)
    B=np.array([[entry(A,v,x,y,n) for x in range(d)] for y in range(d)])
    a=np.arange(d)
    K=(I-I[a^1])/2
    for j in range(n-1):
        b=a^((((a>>j)^(a>>(j+1)))&1)*(3<<j))
        K+=(I-I[b])/2
    assert np.max(abs((K@B-B@K+B/M)[:,:d//2]))<1.e-11
    # A packed block can be absorbed then re-emitted anywhere to its left.
    i=2*M+7
    amp=abs(v[0])*(factorial(M)/(M/2)**M)**2
    for l in range(i-M+1):
        assert abs(abs(entry(A,v,(2**M-1)<<i,(2**M-1)<<l,i+M))-amp)<1.e-11
    return i-M+1
def d(i,j):return F(abs(i-j),i+j+1)
def weights(S,n,xi):
    w=F(1)
    for i in range(n):
        if i in S:w*=F(1,4**(i+1))
        else:
            w*=F(1,2)/xi[i]
            for j in S:
                if j>i:w/=d(i,j)
    return w
def insert(n):
    xi=[F(2*i+1,3*i+2) for i in range(n)]
    count=0
    for mask in range(2**n):
        S={j for j in range(n) if mask>>j&1}
        w=weights(S,n,xi)
        for j in range(n):
            if j in S:continue
            a=F(comb(2*j,j),2*4**j)
            x=xi[j]
            for i in S:x*=d(i,j)
            assert w*a*x==weights(S|{j},n,xi)
            count+=1
    return count
def cov():
    # Gaussian power series transform, and covariance of Gaussian conditioning.
    K=lambda x,y:x*y/(x+y)
    count=0
    for x in [F(1,4),F(3,2),F(6)]:
        for y in [F(1,3),F(1,2),F(2),F(9)]:
            u=(x-1)/(x+1);v=(y-1)/(y+1)
            assert K(x,y)==(1+u)*(1+v)/(2*(1-u*v))
            for a in [F(1),F(5,2),F(7)]:
                assert K(x,y)-K(x,a)*K(y,a)/K(a,a)==K(x,y)*(x-a)*(y-a)/((x+a)*(y+a))
                count+=1
    return count
if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    out={'spin_dimensions':[2,4,6,8,10],'emission_positions':[check_spin(m) for m in [1,3,5,7,9]],
         'exact_insertion_ratios':insert(9),'exact_covariance_identities':cov()}
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(out)

