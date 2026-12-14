"""Dimensionless time; rigorous moving-volume error for the *ideal split circuit*.
No rounding of transcendental functions or fractional powers is required.
"""
from fractions import Fraction as F
import csv
from pathlib import Path

def ceil(x):
    return -((-x).__floor__())

def outward_sci(q, digits=8):
    e=0
    while q<1:q*=10;e-=1
    while q>=10:q/=10;e+=1
    a=ceil(q*10**(digits-1))
    return f'{a//10**(digits-1)}.{a%10**(digits-1):0{digits-1}d}e{e:+d}'

def compute(h,z,entire=False):
    x=h/4
    s=x-x**3/6+x**5/120
    assert s*z<1 and z>1
    f=(1-s/z)/(1-s*z)
    b=(1+s*z)/(1+s/z)
    k=f*b
    P=int(10/h);assert P*h==10
    ratio=k**P/z**11
    term=F(0)
    for m in range(1,P+1):
        n=66+ceil(F(11,10)*m*h)
        term+=k**(m-1)*z**(1-n)
    if entire:
        assert ratio<1
        rep=1/(1-ratio)
    else:
        rep=sum(ratio**j for j in range(20))
    err=F(2829,1000)*s*f*term*rep
    return err,ratio
if __name__=='__main__':
    rows=[];small=0
    for h,a,b in [(F(1,4),2466,2056),(F(1,3),2417,2014),(F(1,2),2297,1905)]:
        for entire,j in [(False,a),(True,b)]:
            z=F(j,1000);err,r=compute(h,z,entire)
            name='all_steps' if entire else 'theta_200'
            row=(str(h),name,str(z),outward_sci(r),outward_sci(err))
            rows.append(row);print(','.join(row))
    with Path(__file__).with_name('volume_circuit.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('h','regime','z','period_ratio_upper','norm_error_upper'));w.writerows(rows)
