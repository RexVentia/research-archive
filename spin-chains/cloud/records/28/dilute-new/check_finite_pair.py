"""Integer/Fraction half-line qubit certificates for p_A=3/128, p_B=63/64.
Uses only numpy object-integer arrays. All reported intervals round outwards."""
from fractions import Fraction as F
from math import factorial, isqrt
import sys
import numpy as np

N=int(sys.argv[1]) if len(sys.argv)>1 else 14
assert N>=14
M,G=192,10**13
ix=np.arange(1<<N,dtype=np.int64)
sw=[ix^((((ix>>j)^(ix>>(j+1))) & 1)*(3<<j)) for j in range(N-1)]
def up(a):return F(-((-a*G).__floor__()),G)
def down(a):return -up(-a)
def root(a):
    x=isqrt(a.numerator*G*G//a.denominator)
    return F(x,G),F(x+1,G)
def elog(a):
    # rigorous log(a), input already restricted to the decimal grid
    assert 0<a<=1
    k=0
    while a<1:a*=2;k+=1
    def mant(x):
        z=(x-1)/(x+1);pw=z;s=F(0)
        for j in range(30):s+=pw/(2*j+1);pw*=z*z
        return 2*s,2*(s+pw/(61*(1-z*z)))
    lo,hi=mant(a);l2,h2=mant(F(2))
    return down(lo-k*h2),up(hi-k*l2)
def hb(a):
    if a==0:return F(0),F(0)
    lo,hi=elog(a);lx,hx=elog(1-a)
    return down(-a*hi-(1-a)*hx),up(-a*lo-(1-a)*lx)
def entropy_interval(a,b):
    return hb(max(F(0),down(a)))[0],hb(min(F(1,2),up(b)))[1]
def build(t):
    den=2**M*factorial(M);z=den
    p=np.ones(len(ix),dtype=object);v=[np.zeros(len(ix),dtype=object) for _ in range(2)]
    for j in range(M+1):
        v[j%2]+=(-1 if j%4 in (1,2) else 1)*z*p
        if j<M:
            assert z*t%(2*j+2)==0
            z=z*t//(2*j+2)
            w=(2*(ix&1)-N)*p
            for pm in sw:w+=p-p[pm]
            p=w
    return v
def asym(t,d,p,num):
    a,b=p.numerator,p.denominator-p.numerator
    lo=ix[(ix&(1<<d))==0];hi=lo^(1<<d)
    w=np.array([a**int(i).bit_count()*b**(N-1-int(i).bit_count()) for i in lo],dtype=object)
    r,j=num
    vr,vi,wr,wi=r[lo],j[lo],r[hi],j[hi]
    occ=a*int(w@(wr*wr+wi*wi));tot=occ+b*int(w@(vr*vr+vi*vi))
    re=int(w@(vr*wr+vi*wi));im=int(w@(vr*wi-vi*wr))
    y=F(occ,tot);c2=F(a*b*(re*re+im*im),tot*tot)
    disc=(1-2*y)**2+4*c2;assert 0<=disc<=1
    l,h=root(disc);e1,e2=entropy_interval(max(F(0),(1-h)/2),max(F(0),(1-l)/2))
    zz=min(y,1-y);z1,z2=entropy_interval(zz,zz)
    # ≤2^{-N}3^t t^{2N−d}/(2N−d)! is a conservative version of the
    # elementary two-leg estimate. ||K_N−N/2||≤N/2. The Taylor
    # remainder below is a norm bound; ray normalisation is safe.
    vol=F(3**t*t**(2*N-d),2**N*factorial(2*N-d))
    err=(F(t*N,2)**(M+1))/factorial(M+1);dt=F(1,4096)
    rad=up(vol+err+dt/6);assert p*(1-p)<F(1,36)
    loss=2*hb(rad)[1]
    return down(z1-e2-loss),up(z2-e1+loss)
print('d,t,halfwidth,G_lo,G_hi')
for t in (7,8):
    state=build(t)
    for d in (0,1):
        a=asym(t,d,F(3,128),state);b=asym(t,d,F(63,64),state)
        mn,mx=down(a[0]-b[1]),up(a[1]-b[0])
        assert mn>0 if (d,t)==(1,8) else mx<0
        print(d,t,'1/4096',float(mn),float(mx),sep=',',flush=True)
