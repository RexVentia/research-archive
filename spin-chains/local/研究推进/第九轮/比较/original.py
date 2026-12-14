"""Enclose the B contribution at the ORIGINAL pair 2.3,2.7. Standard library."""
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
from pathlib import Path
import json
getcontext().prec=28
# lam within 1e-12 by certify.py. Midpoint values through u=24.
lam=F(882542400611,10**12)
h=F(1,200);half=h/2;M=4800;N=160;grid=10**22
def floor(x):return x.numerator//x.denominator
def up(x):return F(-floor(-x*grid),grid)
def evals(a,x):
    y=F(0)
    for c in reversed(a):y=y*x+c
    return y
z,u,w=F(1),F(0),F(0);err=F(0);centers=[]
for i in range(M):
    s=i*h;Z=[z];U=[u];W=[w]
    for j in range(15):
        Z.append(U[j]/(j+1))
        U.append((-lam*Z[j]+s*W[j]+(W[j-1] if j else 0))/(j+1))
        W.append((-s*U[j]-(U[j-1] if j else 0))/(j+1))
    res=(abs(U[-1])+abs(lam*Z[-1]-s*W[-1]-W[-2])+abs(s*U[-1]+U[-2]))*h**15+(abs(W[-1])+abs(U[-1]))*h**16
    err+=up(h*(res+F(1,10**12))+F(3,grid))
    mid=evals(Z,half)
    centers.append(floor((1-mid*mid)*grid))
    z,u,w=[F(floor(evals(a,h)*grid),grid) for a in (Z,U,W)]
assert err*F(10,9)<F(1,10**9)
# Survival of the normalized time law. exp() is correctly rounded in Decimal.
# Inputs are positive integers with <17 digits before the one division.
# When the exact exponent is >100, zero has absolute error <1e-40.
def ex(a,b):
    if a>100*b:return D(0)
    return (-D(a)/D(b)).exp()
def cdf(y,i):
    a=(200*y)**2;b=10*(2*N*i)**2
    return int((27*ex(23*a,b)-23*ex(27*a,b))*grid/4)
total=tail=0
for j in range(N):
    y=2*N+2*j+1;last=0
    for i,v in enumerate(centers,1):
        p=cdf(y,i)
        assert p>=last-5
        total+=v*(p-last)
        last=p
    tail+=grid-last
v=F(total,N*grid**2)
# Global midpoint in y, density-variation and Taylor in u, ODE/CDF roundoff.
e=F(72,24*N*N)+2*h*h+F(52,8)*h*h+F(1,10**8)
lower=v-e;upper=v+e+F(tail,N*grid)
out=dict(lower=floor(lower*10**9)/10**9,upper=-floor(-upper*10**9)/10**9,
         y_nodes=N,u_bins=M,tail_at_nodes=float(F(tail,N*grid)),total_error_excluding_tail=float(e))
Path(__file__).with_name('original.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
