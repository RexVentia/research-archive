"""Integer and rational certificates. No external packages."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
here=Path(__file__).resolve().parent

def atan(x):
    a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(18))
    return a,a+x**37/37
a,b=atan(F(1,5));c,d=atan(F(1,239))
pi_lo,pi_hi=16*a-4*d,16*b-4*c
def ln(x):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    a=2*sum(t**(2*i+1)/(2*i+1) for i in range(20))
    return a,a+2*t**41/(41*(1-t*t))
l,h=ln(F(2))
def negloglo(x):
    n=0
    while x<1:x*=2;n+=1
    return n*l-ln(x)[1]
def entropylo(x):
    return sum(p*negloglo(p) for p in ((1+x)/2,(1-x)/2))
lam=F(882542400611,10**12)
assert lam-F(1,10**12)<4*l/pi_hi<4*h/pi_lo<lam+F(1,10**12)<1
Z=[F(1)];U=[F(0)];W=[F(0)]
for j in range(160):
    Z.append(U[j]/(j+1))
    U.append((-lam*Z[j]+(W[j-1] if j else 0))/(j+1))
    W.append(-(U[j-1] if j else F(0))/(j+1))
S=4
res=(abs(U[-1])+abs(lam*Z[-1]-W[-2])+abs(U[-2]))*S**160+(abs(W[-1])+abs(U[-1]))*S**161
assert S*(res+F(1,10**12))*F(10,9)<F(1,10**9)
D=10**140
coef=[int(v*D) for v in Z]
assert 2*sum(S**i for i in range(len(coef)))<D//10**10
n=1000
def zcap(j):
    z=0
    for v in reversed(coef):z=v+z*(2*j+1)//(2*n)
    return F(abs(z),D)+F(2,10**9)+F(1,2*n)
def ceil(x,u):return F(-(-x*u//1),u)
def floor(x,u=10**8):return float(F(x*u//1,u))
memo={}
def gcap(z):
    z=ceil(z,10000)
    assert z<1
    if z in memo:return memo[z]
    target=h-entropylo(z)
    u=1000000
    left,right=0,u
    while right-left>1:
        m=(left+right)//2
        if entropylo(F(m,u))>target:left=m
        else:right=m
    assert entropylo(F(left,u))>target
    memo[z]=1-F(left,u)**2
    return memo[z]
# Accumulate a lower rectangle sum at the right endpoint for 1/s, rounding down.
scale=10**15
parts={j:F(scale//((j+1)*gcap(zcap(j))),scale) for j in range(1000,4000)}
out={}
for lo,hi in [(1850,2050),(1600,2300),(1000,4000)]:
    out[f'entropy_{lo}_{hi}']=floor(sum(parts[j] for j in range(lo,hi))/(4*pi_hi))
def sqrtlo(x):return F(isqrt((x*scale**2)//1),scale)
a,b=F(185,100),F(205,100)
out['XX']=floor(4*(sqrtlo(b)-sqrtlo(a)-F(1,scale))**2/((b-a)*F(3996,10**6)*4*pi_hi))
out['N']=floor(sqrtlo(1/(4*pi_hi)))
assert out['XX']>2 and out['N']>.28209
out['vector']={key:floor(F(str(val))*4/3) for key,val in out.items() if key!='N'}
out['vector']['N']=floor(sqrtlo(1/(3*pi_hi)))
assert out['vector']['XX']>2.72511 and out['vector']['entropy_1850_2050']>3.68818
out['orthogonal']={key:floor(2*F(str(val))) for key,val in out.items() if key not in ('N','vector')}
out['orthogonal']['N']=floor(sqrtlo(1/(2*pi_hi)))
assert out['orthogonal']['XX']>4.08767 and out['orthogonal']['entropy_1850_2050']>5.53228
(here/'checked.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(out)

