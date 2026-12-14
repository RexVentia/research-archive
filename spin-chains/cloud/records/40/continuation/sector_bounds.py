"""Outward arithmetic for a finite Dicke-sector implication on 27 named sites."""
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from mpmath import iv
from block_tensor import nn
iv.dps=46
here=Path(__file__).resolve().parent
def upper_print(x):
    # Explicit upward rounding on a 1e-10 grid after allowing binary endpoint conversion.
    r=F.from_float(float(x.b))+F(1,10**13)
    a=-((-r*10**10).__floor__())
    return ('-' if a<0 else '')+f'{abs(a)//10**10}.{abs(a)%10**10:010d}'

def entropy(x):
    return -x*iv.log(x)-(1-x)*iv.log(1-x)

def bound(T,m,n):
    assert m<n and n%4==0 and F(T,m+2)<1
    tail=nn(F(T)**(m+1)/factorial(m+1)/(1-F(T,m+2)))
    eta=lambda s:iv.sqrt(nn(F(s*(s-1),(n-1)*(n-s+1))))
    ans=nn(0)
    for p in (F(1,2),F(1,4)):
        c=iv.sqrt(nn(p*(1-p)))
        dy=4*tail+eta(m)
        dc=(2*(1+c)*tail+eta(m+1))/c
        distance=iv.sqrt(dy**2+dc**2)
        assert distance<nn('.5')
        ans+=2*entropy(distance)
    return ans

def main():
    n=2**24;m=540;t=135
    error=bound(t,m,n)
    witnesses=here/'inputs'/'witnesses_1_to_27.csv'
    if not witnesses.exists():witnesses=here.parent/'original/research/witnesses_1_to_27.csv'
    with witnesses.open() as f:rows=list(csv.DictReader(f))
    assert [int(r['d']) for r in rows]==list(range(1,28))
    assert all(F(r['theta'])<=t for r in rows)
    with (here/'fixed_sector_signed.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('site','theta','half_line_upper','common_error_upper','Dicke_reconstruction_upper'))
        for r in rows:
            cap=nn(F(r['gap_upper_nat']))+error
            assert cap<0
            w.writerow((r['d'],r['theta'],r['gap_upper_nat'],upper_print(error),upper_print(cap)))
    print('N',n,'spectator',m,'T',t,'uniform entropy-gap error upper',upper_print(error),
          'largest signed upper',upper_print(nn(max(F(r['gap_upper_nat']) for r in rows))+error))
if __name__=='__main__':main()

def weighted_checks():
    t=135;m=540;r=m+1
    E=nn(F(t)**r/factorial(r)/(1-F(t,r+1)))
    for n,k,w,cut in ((16*r,None,iv.exp(nn(F(r,6))),F(5,10**51)),
                      (20*r,8*r,nn(F(5,4))**r*iv.exp(nn(F(r,14))),F(25,10**22))):
        gap=nn(0)
        for p in (F(1,4),F(1,2)):
            c=iv.sqrt(nn(p*(1-p)))
            y=2*(1+w)*E
            a=2*(1+w/c)*E
            x=iv.sqrt(y*y+a*a)
            assert x<nn('.5')
            gap+=2*x*(1-iv.log(x))
        assert gap<nn(cut)
        print('weighted N=',n,'k=',k,'uniform gap upper',float(gap.b),'verified less than',str(cut))
if __name__=='__main__':weighted_checks()

def compact_shared_case():
    from math import comb
    n,k,r,t=1680,768,720,135
    tail=nn(F(t)**r/factorial(r)/(1-F(t,r+1)))
    assert r<=min(k,n-k)
    gap=nn(0)
    for p in (F(1,2),F(1,4)):
        # Successive weight ratios increase. Maxima are at an endpoint of 0..r.
        w=nn(max((1-p)**r*F(comb(n,r),comb(n-k,r)),
                 p**r*F(comb(n,r),comb(k,r))))
        c=iv.sqrt(nn(p*(1-p)))
        d=iv.sqrt((2*(1+w)*tail)**2+(2*(1+w/c)*tail)**2)
        assert d<nn('.5')
        gap+=2*d*(1-iv.log(d))
    assert gap<nn('0.000001136')
    witnesses=here/'inputs'/'witnesses_1_to_27.csv'
    if not witnesses.exists(): witnesses=here.parent/'original/research/witnesses_1_to_27.csv'
    with witnesses.open() as f:rows=list(csv.DictReader(f))
    with (here/'single_trajectory_signs.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(('site','theta','half_line_upper','uniform_gap_error_upper','single_trajectory_upper'))
        for row in rows:
            g=nn(F(row['gap_upper_nat']))+gap
            assert g<0 and F(row['theta'])<=t
            w.writerow((row['d'],row['theta'],row['gap_upper_nat'],upper_print(gap),upper_print(g)))
    print('single shared trajectory, N 1680, k 768, spectator 719, T 135, gap error upper',upper_print(gap))
if __name__=='__main__':compact_shared_case()
