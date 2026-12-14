"""Independent rational checks. No floating point decisions or project imports."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

def atan(q):
    x=F(1,q)
    t=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(16))
    return t,t+x**33/33
l,h=atan(5)
u,v=atan(239)
pl,ph=16*l-4*v,16*h-4*u

def log_unit(x):
    assert 1<=x<=2
    y=(x-1)/(x+1)
    t=sum(2*y**(2*k+1)/(2*k+1) for k in range(24))
    return t,t+2*y**49/(49*(1-y*y))
ll,lh=log_unit(F(2))
def selfinfo(p):
    n=0
    while p<1:
        n+=1
        p*=2
    return n*ll-log_unit(p)[1]
def entropy(x):
    return sum(p*selfinfo(p) for p in ((1+x)/2,(1-x)/2))
def dec(x,upper=False):
    assert isinstance(x,F)
    y=-((-x*10**12)//1) if upper else x*10**12//1
    return f'{y//10**12}.{y%10**12:012d}'

# Independent continuous enclosure of z without a spatial grid.
L=F('0.882542400611')
assert L-F('1e-12')<4*ll/ph<4*lh/pl<L+F('1e-12')
N=80
z,u,v=[F(1)],[F(0)],[F(0)]
for j in range(N):
    z1=u[j]/(j+1)
    u1=(-L*z[j]+(v[j-1] if j else F(0)))/(j+1)
    v1=-(u[j-1] if j else F(0))/(j+1)
    z.append(z1);u.append(u1);v.append(v1)
B=F('2.1')
res=(abs(u[-1])+abs(L*z[-1]-v[-2])+abs(u[-2]))*B**N
res+=(abs(v[-1])+abs(u[-1]))*B**(N+1)
assert L>F('.81')
err=B*(res+F('1e-12'))*10/9
assert err<F('1e-8')

def bern(a,b):
    # coefficient of t^k in z(a+(b-a)t), then degree N Bernstein coordinates
    c=[(b-a)**k*sum(z[j]*comb(j,k)*a**(j-k) for j in range(k,N+1)) for k in range(N+1)]
    d=[sum(c[k]*comb(i,k)/comb(N,k) for k in range(i+1)) for i in range(N+1)]
    return max(map(abs,d))+err

# log(1+x) >= x - x^2/2 for 0 < x < 1. Keep six alternating terms.
x=F(32)/(1+256/pl)**2
assert 0<x<1
lam=sum((-1)**(j+1)*x**j/j for j in range(1,7))
out={}
for name,a,b,cap,cut,eta in [
    ('original',F('1.85'),F('2.05'),F('.117'),F('.998'),F(1)),
    ('one_step',F('1.80'),F('2.10'),F('.130'),F('.9976'),F(8,11))]:
    bound=bern(a,b)
    assert bound<cap
    w=b-a
    C=3*b/(128*pl*lam)
    # pi cancels exactly in w*c^2/(2*C_b)
    deficit=w*32*lam/(3*b)
    gap=entropy(cap)+entropy(cut)-lh
    frac=1-(1-eta*deficit)/cut**2
    density=frac*w/(b*log_unit(b/a)[1])
    assert gap>F('.0005') and frac>0
    if name=='original':
        assert 2*C/a<F('3.523849186016') and 1-deficit<F('.995118')
        assert density>F('.0008460986') and frac>F('.000890')
    else:
        assert gap>F('.0007') and density>F('.00036')
    out[name]=dict(z_abs_upper=dec(bound,True),entropy_gap_before_o1_lower=dec(gap),
        xx_upper=dec(1-deficit,True),energy_upper=dec(2*C/a,True),
        time_average_fraction_lower=dec(frac),density_lower=dec(density))

# Exact one-excitation obstruction to inferring fixed-window bounds by domination.
w=[2,-3,0,1]
assert sum(w)==sum(i*c for i,c in enumerate(w))==0
assert sum((i-1)*c for i,c in enumerate(w[:3]))==-2
out['counterexample']=dict(amplitudes=w,three_site_g=str(F(1,4)*F(4,2*sum(t*t for t in w))),all_m_ge_4=0)
out['ode_uniform_error_upper']=dec(err,True)
print(json.dumps(out,indent=2))
Path(__file__).with_name('核验结果.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
