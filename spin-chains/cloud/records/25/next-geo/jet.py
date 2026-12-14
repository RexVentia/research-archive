"""Independent exact prefix first-reflection Taylor coefficients, p=1/2.
Uses the rotated vacuum basis: 2f=I+X0, 2h=I-SWAP.
"""
from math import comb
import numpy as np
from fractions import Fraction as F

def derivatives(n,d,up):
    ids=np.arange(1<<n)
    links=[ids^((((ids>>j)^(ids>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    v=np.zeros(1<<n,dtype=object);v[0]=1
    v0=[];v1=[];ix=ids[ids&(1<<d)==0]
    for k in range(up+1):
        v0.append(v[ix]);v1.append(v[ix|(1<<d)])
        w=v+v[ids^1]
        for sw in links:w=w+v-v[sw]
        v=w
    seq=[]
    for m in range(up+1):
        row=[]
        # Coefficients of (-i)^m, before division by m!, for physical 2^-m scale.
        for a,b in ((v0,v0),(v1,v1),(v1,v0)):
            row.append(F(sum((-1)**(m-r)*comb(m,r)*(a[r]@b[m-r]) for r in range(m+1)),2**m))
        seq.append(row)
    return seq

if __name__=='__main__':
    count=0
    for n in range(1,10):
        for d in range(n):
            m=2*n-d
            x,y=derivatives(n,d,m),derivatives(n+1,d,m)
            assert x[:m]==y[:m]
            diff=[b-a for a,b in zip(x[m],y[m])]
            assert diff==[0,0,F((-1)**(m-2),2**m)],(n,d,diff)
            count+=1
    print(f'{count} exact reflection-jet checks passed, p=1/2, N=1..9')

def charge_derivative(n,d,p,m):
    ids=np.arange(1<<n);pm=[ids^((((ids>>i)^(ids>>(i+1)))&1)*(3<<i)) for i in range(n-1)]
    w=np.array([p.numerator**j.bit_count()*(p.denominator-p.numerator)**(n-j.bit_count()) for j in range(1<<n)],dtype=object)
    w*=((ids>>d)&1);v=np.ones(1<<n,dtype=object);rs=[v]
    for k in range(m):
        v=2*(ids&1)*rs[-1]
        for z in pm:v=v+rs[-1]-rs[-1][z]
        rs.append(v)
    return F(sum((-1)**(m-j)*comb(m,j)*(w@(rs[j]*rs[m-j])) for j in range(m+1)),2**m*p.denominator**n)*(-1)**(m//2)

if __name__=='__main__':
    count=0
    for n in range(1,10):
        for d in range(0,n,2):
            for p in (F(1,4),F(1,2),F(1,3)):
                m=2*n-d
                x=charge_derivative(n+1,d,p,m)-charge_derivative(n,d,p,m)
                assert x==F((-1)**(m//2),2**(m-2))*p*(1-p)
                count+=1
    print(f'{count} exact even-site occupation derivative checks passed')

if __name__=='__main__':
    count=0
    for n in range(2,10):
        for d in range(1,n,2):
            for p in (F(1,4),F(1,2),F(1,3)):
                m=2*n-d;k=m+1
                val=charge_derivative(n+1,d,p,k)-charge_derivative(n,d,p,k)
                assert val==F((-1)**(k//2+m-2),2**(m-2))*p*(1-p)*(m+F(1,2)-2*p)
                count+=1
    print(f'{count} exact odd-site occupation derivative checks passed')
