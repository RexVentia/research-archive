"""Sign certificates for alpha = 7/6 using integers and fractions alone."""
from fractions import Fraction as F
from math import isqrt
import csv
from pathlib import Path

Q=10**30

def lower_scaled_root(x,n):
    """Return floor(Q * x**(1/n)), for 0 <= x <= 1."""
    p=x.numerator*Q**n
    q=x.denominator
    if n==2:
        return isqrt(p//q)
    lo,hi=0,Q+1
    while hi-lo>1:
        m=(lo+hi)//2
        if m**n*q<=p:lo=m
        else:hi=m
    return lo

def root_enclosure(bounds,n):
    lo,hi=bounds
    return F(lower_scaled_root(lo,n),Q), F(lower_scaled_root(hi,n)+1,Q)

def plus(a,b): return (a[0]+b[0],a[1]+b[1])
def minus(a,b): return (a[0]-b[1],a[1]-b[0])
def product(a,b): return (a[0]*b[0],a[1]*b[1])
def inverse_ordered_complement(a):return (1-a[1],1-a[0])

def power_seven_sixths(bounds):
    return root_enclosure((bounds[0]**7,bounds[1]**7),6)

def binary_moment(small):
    return plus(power_seven_sixths(small),power_seven_sixths(inverse_ordered_complement(small)))

def moments(x,p,u):
    det=x*(p-u-p*p*x)
    rad=1-4*det
    sr=root_enclosure((rad,rad),2)
    # rationalized smaller eigenvalue, exact even at det=0
    sm=(2*det/(1+sr[1]),2*det/(1+sr[0]))
    return binary_moment(sm),binary_moment((p*x,p*x))

def main():
    rows=[]
    for x,sign in [(F(1),-1),(F(1,4),1),(F(1,10),-1)]:
        rA,dA=moments(x,F(1,10),F(9,100))
        rB,dB=moments(x,F(1,2),F(49,400))
        lo,hi=minus(product(rA,dB),product(rB,dA))
        assert hi<0 if sign<0 else lo>0
        scale=10**13
        outlo=(lo*scale).__floor__(); outhi=(hi*scale).__ceil__()
        print(x,outlo,outhi,'units 10^-13')
        rows.append([str(x),outlo,outhi,13,sign])
    with Path(__file__).with_name('reentrant_certificate.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['x','lower_integer','upper_integer','denominator_power_of_ten','sign_of_D']);w.writerows(rows)
if __name__=='__main__':main()
