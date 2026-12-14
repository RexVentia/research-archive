"""Reported volume bounds and a rational check of exponential cone speed."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from collar import D,ceil_frac,kernels,volume
import csv

def exp_bounds(x):
    n=64
    t=sum(x**j/factorial(j) for j in range(n))
    return t,t+x**n/factorial(n)/(1-x/(n+1))
def speed(b=6,s=32):
    lam,vel={6:(F(153,100),F(2131,1000)),8:(F(139,100),F(2053,1000))}[b]
    x=1/exp_bounds(lam/s)[0]
    u=kernels(b,s);n=len(u)-1
    right=sum(F(u[j],D)*x**(j-1) for j in range(1,n+1))+x**n/(1-x)
    result=right/s*exp_bounds(lam*b/vel)[1]
    assert result<1
    return result,vel/(1+vel)
if __name__=='__main__':
    v,ratio=speed();print('Laplace comparison factor <',ceil_frac(v,10**9)/1e9,'; half-line volume ratio',ratio,float(ratio),flush=True)
    v8,ratio8=speed(8);print('9-spin collar factor <',ceil_frac(v8,10**9)/1e9,'; ratio',ratio8,flush=True)
    with Path(__file__).with_name('volume.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['N','site','theta','b','parts','trace_upper_A','trace_upper_B'])
        for d in [25,26,27,30]:
            for t in [120,124,126,128,130,132,134,136,138,140,142]:
                a=volume(114,d,t,2);b=volume(114,d,t,1)
                w.writerow([114,d,t,6,32,format(ceil_frac(a,10**12)/1e12,'.12f'),format(ceil_frac(b,10**12)/1e12,'.12f')]);f.flush()
