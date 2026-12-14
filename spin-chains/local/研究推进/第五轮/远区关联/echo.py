"""Uniform finite-volume error for true dynamics only. Exact rational checks."""
from fractions import Fraction as F
from math import factorial
import csv
from pathlib import Path
D=Path(__file__).resolve().parent

def exp_up(x):
    # Positive or negative argument, repeatedly halve then use a geometric tail.
    k=0
    while abs(x)>1:x/=2;k+=1
    y=sum(x**j/factorial(j) for j in range(31))+F(2,factorial(31))
    return y**(2**k)

def bound(n,d,t,kind):
    gap=n-1-d
    if kind=='simple':
        # lambda=5/2, z=2, mu/lambda=3/10. Upper root by integer bisection.
        lam,z=F(5,2),F(2)
        unit=10**90
        lo,hi=0,unit
        target=F(unit**10,lam**(3*gap))
        while lo+1<hi:
            mid=(lo+hi)//2
            if mid**10>=target:hi=mid
            else:lo=mid
        assert hi**10>=target
        factor=F(hi,unit)
    else:
        # Every 12-hop improvement uses round 2 kernel bound; remainder discarded.
        lam,z=F(121,100),F(3,2)
        mu=(z-1/z)/2
        factor=exp_up(-mu*(gap//12)*12/F(1911,1000))
    mu=(z-1/z)/2
    ans=(1/mu+1/(lam-mu))*z**(1-n)*exp_up(mu*t)*factor
    # Decimal upper rounding at 2 significant figures, compare by rational arithmetic.
    ans=min(F(1),ans)
    q=F(1,10)
    while ans<10*q:q/=10
    rounded=((ans/q).__ceil__())*q
    text=f'{float(rounded):.1e}'
    assert F(text)>=ans
    return text

if __name__=='__main__':
    with (D/'echo.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('N d_max t_max simple_upper round2_upper'.split())
        for n in [431,521]:
            for d in [31,35,40,42,45,50,64]:
                for t in [300,400,450,500,550,575,600]:
                    w.writerow([n,d,t,*[bound(n,d,t,k) for k in ('simple','round2')]])
