"""Exact half-line upper certificates. No floating-point values enter the decisions."""
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json,numpy as np
here=Path(__file__).resolve().parent
S=1<<42
dt=F(1,16)
order=16
r=F(5,2)
lam=(r-1/r)/2
def exp_up(x):
    a=F(1); b=a
    for i in range(1,97):
        a*=x/i
        b+=a
    assert x<48
    return b+a*x/97*2
def log_low(x):
    z=(x-1)/(x+1)
    return 2*sum(z**i/i for i in range(1,128,2))
def sqrt_up(x):
    return F(isqrt(x.numerator*10**24//x.denominator)+1,10**12)
def up(x):
    return -(-x*10**10//1)*F(1,10**10)
def twice_H(v,n):
    # site 0 is the least significant bit. Each column is scaled by S*sqrt(2**n).
    assert n<=16 and -2**54<=int(v.min()) and int(v.max())<=2**54
    out=np.zeros_like(v)
    out[1::2]=2*v[1::2]
    for j in range(n-1):
        a=v.reshape(-1,4,1<<j,2)
        b=out.reshape(a.shape)
        z=a[:,1]-a[:,2]
        b[:,1]+=z
        b[:,2]-=z
    return out
def advance(v,n):
    term=v
    w=v.copy()
    for l in range(1,order+1):
        h=twice_H(term,n)
        term=np.stack((h[:,1],-h[:,0]),axis=1)//(32*l)
        assert int(term.min())>=-2**54 and int(term.max())<=2**54
        w+=term
    return w
def local(v,n,j):
    assert int(v.min())>=-2**54 and int(v.max())<=2**54
    a=v.reshape(-1,4,1<<j,2)
    diff=(a[:,1]-a[:,2]).ravel().tolist()
    return F(sum(x*x for x in diff),2*(1<<n)*S*S)
def run(j,n):
    k=F(2*j+1,2)
    lo,hi=(20*k/41)**2,(20*k/37)**2
    v=np.zeros((1<<n,2),dtype=np.int64)
    v[:,0]=S
    # Roundoff in each term <=2/S in norm, recurrence amplification <= e <3.
    cost=6*order*F(1,S)+F(4,factorial(order+1))
    t=F(0); val=F(0); length=F(0); cutmax=F(0)
    while t<hi:
        end=min(t+dt,hi)
        if end>lo:
            width=end-max(t,lo)
            err=(t/dt)*cost
            assert err<1
            cut=up((exp_up(lam*end)-1)/lam/r**n)
            cutmax=max(cutmax,cut)
            val+=width*(sqrt_up(local(v,n,j))+err+dt+cut)**2
            length+=width
        if end<hi:v=advance(v,n)
        t+=dt
    assert length==hi-lo
    B=up(val)
    ratio=up(B/log_low(k))
    assert ratio<F(45079,100000),(j,ratio)
    return dict(j=j,N=n,cut_norm_upper=str(cutmax),B_upper=str(B),
                normalized_upper=str(ratio),decimal_upper=f'{float(ratio):.10f}')
if __name__=='__main__':
    rows=[]
    for j,n in enumerate([6,6,8,10,13,16],1):
        rows.append(run(j,n))
        print(rows[-1],flush=True)
    (here/'certified.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
