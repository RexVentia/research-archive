"""Trace distance of the half-line site vs its open-chain approximation.
Use published tail(n,s,p) and an independent factorial observable tail.
"""
from fractions import Fraction as F
from math import factorial, log, sinh, acosh, lgamma, exp
from pathlib import Path
from functools import cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'next-distance'))
from check import tail

def echo(n,d,t,s,p):
    t,s=F(t),F(s); L=n-d; u=t-s
    assert 0<=u<L+1
    return tail(n,s,p)+u**L/(2*factorial(L)*(1-u/(L+1)))
def logsum(x,y):
    m=max(x,y);return m+log(exp(x-m)+exp(y-m))
def opt(n,d,t,p):
    L=n-d
    def score(s):
        z=[k/20 for k in range(22,101)]; left=min(-(n-1)*log(a)+(a-1/a)*s/2-2*log((a-1/a)/2) for a in z)+log(float((p*(1-p)/2)**.5));u=t-s
        right= -1e50 if u==0 else L*log(u)-lgamma(L+1)-log(2*(1-u/(L+1)))
        return logsum(left,right)
    sel=min((k/4 for k in range(4*t+1) if t-k/4<L+1),key=score)
    s=F(sel);return s,echo(n,d,t,s,p)
if __name__=='__main__':
    print('n,d,t,s,local_bound,old_global');
    for n,d,t in [(102,23,85),(102,23,88),(102,27,88),(102,27,100),(102,27,105),(155,27,200),(160,27,200),(168,27,200),(175,27,200),(180,27,200),(190,27,200),(200,27,200),(220,27,200)]:
        s,val=opt(n,d,t,F(1,2));print(n,d,t,float(s),float(val),float(tail(n,F(t),F(1,2))),sep=',')

from check import sqceil
from local_bounds import exp_pos
@cache
def arrival(n,s,p):
    if not s:return F(0)
    opts=[F(k,20) for k in range(22,121)]
    def score(z):
        f=float(z); b=(f-1/f)/2
        return -(n-1)*log(f)+b*float(s)-log(b)
    z=min(opts,key=score);b=(z-1/z)/2
    return min(F(1),sqceil(p*(1-p)/2)/z**(n-1)*(exp_pos(b*s,max(240,int(b*s)+60))[1]-1)/b)
@cache
def response(K,u):
    if not u:return F(0)
    if u>=K+1:return F(1)
    return min(F(1),u**K/(factorial(K)*(1-u/(K+1))))

def product_bound(n,d,t,p,step=F(1)):
    nt=int(F(t)/step); assert nt*step==t
    total=F(0);scale=10**45
    for j in range(nt):
        left=j*step; term=arrival(n,left+step,p)*response(n-d-1,t-left)
        total+=F(-((-term.numerator*scale)//term.denominator),scale)*step
    return total
