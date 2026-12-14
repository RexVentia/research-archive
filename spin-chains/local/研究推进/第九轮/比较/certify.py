"""Rational residual certificate for the limiting B profile. Standard library."""
from fractions import Fraction as F
from pathlib import Path
import json
def atan(x):
    a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(18))
    return a,a+x**37/37
def log_unit(x):
    # 1 <= x <= 2
    assert 1<=x<=2
    y=(x-1)/(x+1)
    a=2*sum(y**(2*i+1)/(2*i+1) for i in range(22))
    return a,a+2*y**45/(45*(1-y*y))
lo,hi=log_unit(F(2))
def neglog(x):
    n=0
    while x<1:x*=2;n+=1
    a,b=log_unit(x)
    return n*lo-b,n*hi-a
def entropy(x):
    return [sum(p*neglog(p)[i] for p in ((1-x)/2,(1+x)/2)) for i in range(2)]
a,b=atan(F(1,5));c,d=atan(F(1,239))
pi=(16*a-4*d,16*b-4*c)
lam=F(882542400611,10**12)
assert lam-F(1,10**12)<4*lo/pi[1]<4*hi/pi[0]<lam+F(1,10**12)<1
# z'=u, u'=-lambda*z+s*w, w'=-s*u
Z=[F(1)];U=[F(0)];W=[F(0)]
for j in range(96):
    Z.append(U[j]/(j+1))
    U.append((-lam*Z[j]+(W[j-1] if j else 0))/(j+1))
    W.append(-(U[j-1] if j else F(0))/(j+1))
S=F(21,10)
# The vector norm sqrt(lam*z^2+u^2+w^2) is preserved for the
# homogeneous equation. True |z|<=1 controls the parameter mismatch.
res=(abs(U[-1])+abs(lam*Z[-1]-W[-2])+abs(U[-2]))*S**96+(abs(W[-1])+abs(U[-1]))*S**97
assert lam>F(81,100)
err=S*(res+F(1,10**12))*F(10,9)
assert err<F(1,10**9)
def poly(x):
    a=F(0)
    for v in reversed(Z):a=a*x+v
    return a
def band(start,end,cap,x):
    values=[abs(poly(F(j,1000))) for j in range(start,end+1)]
    # Nearest mesh point, |z'|<=sqrt(lambda_true)<1
    upper=max(values)+err+F(1,2000)
    assert upper<cap
    gap=entropy(cap)[0]+entropy(x)[0]-hi
    assert gap>0
    return dict(start=start,end=end,abs_z_upper_rounded_up=(upper*10**8).__ceil__()/10**8,
                cap=str(cap),x=str(x),x_squared=str(x*x),
                B_lower=(entropy(cap)[0]*10**10).__floor__()/10**10,
                gap_lower=(gap*10**10).__floor__()/10**10)
out=[band(1850,2050,F(117,1000),F(998,1000)),band(1800,2100,F(13,100),F(997,1000)),band(1600,1900,F(1,5),F(99,100))]
assert out[0]['gap_lower']>.001
Path(__file__).with_name('certified.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
