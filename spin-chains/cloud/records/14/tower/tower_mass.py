"""Outward decimal enclosures for bare edge-string weights in truncated tilted preparations."""
from fractions import Fraction
from math import log,log1p,sqrt
from pathlib import Path
import csv
from scipy.optimize import brentq

def coefficients(k,extra):
    den=2*k-1
    coeff=[1]+[0]*extra
    norm_num=1
    for i in range(1,k+1):
        a=2*i-3
        norm_num*=den*den-a*a
        for m in range(1,extra+1):
            coeff[m]+=a*coeff[m-1]
    cumul=0
    for a in coeff:
        cumul=cumul*den+a
    return norm_num*cumul*cumul, den**(2*(k+extra))

def decimal_str(x,digits):
    return str(x//10**digits)+'.'+str(x%10**digits).zfill(digits)

def rate(p):
    z=brentq(lambda z:log(4*p/(1-p))+2*log(z)+2*(1-z)*log1p(-z)/z,
             .0001,1-1e-14,xtol=1e-15)
    return z,-z/log1p(-z),log(z*z/(1-p))

def main():
    dig=90
    with Path(__file__).with_name('bare_weight.csv').open('w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['N','p','total_lo','total_hi','minus_log_total_over_N','max_weight_k','asymptotic_rate','asymptotic_k_over_N'])
        for n in (8,16,32,64,96,128,192,256):
            table=[coefficients(k,n-k) for k in range(2,n+1)]
            for p in (Fraction(1,4),Fraction(1,2)):
                best=Fraction(0);bestk=None;lo=0;hi=0
                for k,(num,den) in enumerate(table,start=2):
                    wk=p**k*(1-p)**(n-k)*Fraction(num,den)
                    if wk>best:
                        best=wk;bestk=k
                    q,r=divmod(wk.numerator*10**dig,wk.denominator)
                    lo+=q;hi+=q+bool(r)
                z,a,x=rate(float(p))
                w.writerow([n,str(p),decimal_str(lo,dig),decimal_str(hi,dig),
                            -log((lo+hi)/2/10**dig)/n,bestk,x,a])
                print(n,p,'rate',round(-log((lo+hi)/2/10**dig)/n,6),'peak k',bestk,flush=True)
if __name__=='__main__':main()
