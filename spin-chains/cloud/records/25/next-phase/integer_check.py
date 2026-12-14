"""Stand-alone integer/Fraction check at site 0, theta=13/2. No MPS and no floating decisions."""
from fractions import Fraction as F
from math import factorial,isqrt
import numpy as np

N, M = 12, 162
t=F(13,2)
den = 4**M * factorial(M)
ix=np.arange(2**N,dtype=np.int64)
swaps=[ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j)) for j in range(N-1)]
power=np.ones(len(ix),dtype=object)
poly=[np.zeros(len(ix),dtype=object) for channel in range(2)]
weight=den
for k in range(M+1):
    poly[k%2]+=(-1 if k%4>=2 else 1)*weight*power
    if k<M:
        assert (weight*13)%(4*(k+1))==0
        weight=weight*13//(4*(k+1))
        new=(2*(ix&1)-N)*power
        for perm in swaps:new+=power-power[perm]
        power=new
def up(x,D=10**10):return F(-((-x*D).__floor__()),D)
def low(x):return -up(-x)
def roots(x,D=10**12):
    a=isqrt(x.numerator*D**2//x.denominator)
    return F(a,D),F(a+1,D)
def coef(z):
    n=80;lo=sum(z**(2*j)/F(2*j+1) for j in range(n))
    return 2*lo,2*(lo+z**(2*n)/(2*n+1)/(1-z*z))
def convert(a):
    x,y=poly
    p=F(a,4)
    wo=np.array([a**i.bit_count()*(4-a)**(N-1-i.bit_count()) for i in range(2**(N-1))],dtype=object)
    # entries with LSB 1 encode physical occupancy at site 0
    xr,xi,yr,yi=x[::2],y[::2],x[1::2],y[1::2]
    form=4**(N-1)*den**2
    occ=p*F(int(wo@(yr*yr+yi*yi)),form)
    cr=int(wo@(xr*yr+xi*yi));ci=int(wo@(xr*yi-xi*yr))
    ur=p*(1-p)*F(cr*cr+ci*ci,form*form)
    # Finite vector Taylor remainder bounded spectrally; overall phase is immaterial.
    trunc=(t*N/2)**(M+1)/factorial(M+1)
    # Round-trip elementary bound, d=0, c/sqrt(2)<=1/2, exp(t)<3^7.
    vol=F(3**7,2**N)*t**(2*N)/factorial(2*N)
    err=up(vol+trunc*(2+trunc))
    zl=max(0,low(abs(1-2*occ)-2*err));zh=min(1,up(abs(1-2*occ)+2*err))
    ul=max(0,low(roots(ur)[0]-err))**2;uh=min(F(1,2),up(roots(ur)[1]+err))**2
    vl=(1-zh**2)/4;vh=(1-zl**2)/4
    assert 0<vl<=vh
    return (low(ul/vh),up(uh/vl)),(low(ul*coef(zl)[0]),up(uh*coef(zh)[1])),up(vh-ul),up(uh),err
a,b=convert(2),convert(1)
Mhi=up(a[2]+b[3]-F(1,4));Qlo=low(b[1][0]-a[1][1]);wlo=low(b[0][0]-a[0][1])
assert Mhi<F(-36,1000) and Qlo>F(36,1000) and wlo>F(21,100)
print('N,M,E,rational_upper_m,rational_lower_Qdiff,rational_lower_wdiff')
print(N,M,a[4],Mhi,Qlo,wlo,sep=',')
print('Display:',float(a[4]),float(Mhi),float(Qlo),float(wlo))
