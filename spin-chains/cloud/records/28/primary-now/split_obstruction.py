"""Rational Taylor verification of the bulk split-circuit phase obstruction."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import csv

D=10**24

def enclose(lo,hi=None):
    if hi is None:hi=lo
    return Q((lo*D).__floor__(),D),Q((hi*D).__ceil__(),D)
def add(a,b):return enclose(a[0]+b[0],a[1]+b[1])
def sub(a,b):return enclose(a[0]-b[1],a[1]-b[0])
def mul(a,b):
    products=[x*y for x in a for y in b]
    return enclose(min(products),max(products))
def div(a,b):
    assert b[0]>0
    return mul(a,enclose(1/b[1],1/b[0]))
def series(x,fn):
    assert 0<=x<=Q(8,5)
    if fn=='atan':assert x<1
    def summand(j):
        if fn=='sin':return x**(2*j+1)/factorial(2*j+1)
        if fn=='cos':return x**(2*j)/factorial(2*j)
        return x**(2*j+1)/(2*j+1)
    last=24
    total=sum((-1)**j*summand(j) for j in range(last+1))
    return enclose(total-summand(last+1),total)
def increasing(a,fn):
    if fn=='sin':assert a[1]<Q(157,100)
    return series(a[0],fn)[0],series(a[1],fn)[1]
def print_interval(a,scale=10**10):
    n=(a[0]*scale).__floor__();m=(a[1]*scale).__ceil__()
    digits=len(str(scale))-1
    def fmt(t):
        u=abs(t);return ('-' if t<0 else '')+f'{u//scale}.{u%scale:0{digits}d}'
    return fmt(n),fmt(m)
def phase_comparison(h):
    x=h/4;s=series(x,'sin');c=series(x,'cos')
    one=enclose(Q(1));two=enclose(Q(2));four=enclose(Q(4));M=enclose(200/h)
    re=mul(s,s);im=mul(s,c)
    phase_pi=mul(M,sub(enclose(h),mul(four,increasing(div(im,add(one,re)),'atan'))))
    double_angle=div(mul(two,mul(re,im)),add(one,sub(mul(re,re),mul(im,im))))
    minus_phase_half=mul(M,mul(two,increasing(double_angle,'atan')))
    spread=add(phase_pi,minus_phase_half)
    if spread[0]>Q(22,7):universal=one
    else:universal=increasing(div(spread,two),'sin')
    a=increasing(div(minus_phase_half,two),'sin')
    sqrt_3_over_2=enclose(Q(8660254037844386,10**16),Q(8660254037844387,10**16))
    assert 4*sqrt_3_over_2[0]**2<3<4*sqrt_3_over_2[1]**2
    b=mul(a,sqrt_3_over_2)
    return [print_interval(v) for v in (phase_pi,minus_phase_half,spread,universal,a,b)]
if __name__=='__main__':
    rows=[]
    for h in (Q(1,4),Q(1,3),Q(1,2)):
        vals=phase_comparison(h)
        row=(str(h),*(q for pair in vals for q in pair))
        rows.append(row); print(row)
    with Path(__file__).with_name('split_obstruction.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['h']+[q+'_'+s for q in ('eta_pi','minus_eta_pi_over2','phase_spread','unrestricted_witness','p50_witness','p25_witness') for s in ('lo','hi')]);w.writerows(rows)
