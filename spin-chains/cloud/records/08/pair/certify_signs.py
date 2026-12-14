"""Outward enclosures of infinite-line XXX two-site entropy gaps at integer times."""
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from mpmath import iv

def apply_H(v):
    out={}
    for (a,b),value in v.items():
        for pos in ((a-1,b),(a,b+1)):
            out[pos]=out.get(pos,0)+value
        if a+1<b:
            for pos in ((a+1,b),(a,b-1)):
                out[pos]=out.get(pos,0)+value
        else:
            out[(a,b)]=out.get((a,b),0)+2*value
    return out

def probabilities(theta,degree):
    # Backward Horner on 1+(-i theta H2/2)/1(1+.../degree).
    start=(0,1)
    re,im,den={start:1},{},1
    for j in range(degree,0,-1):
        den*=2*j
        re,im=({p:theta*v for p,v in apply_H(im).items()},
               {p:-theta*v for p,v in apply_H(re).items()})
        re[start]=re.get(start,0)+den
    x=F(re.get(start,0)**2+im.get(start,0)**2,den**2)
    def partial(p):
        return sum(site in start for site in p)==1
    m=F(sum(v*v for comp in (re,im) for p,v in comp.items() if partial(p)),den**2)
    eta=F((3*theta)**(degree+1),factorial(degree+1))
    error=eta*(2+eta)
    return x,m,eta,error

def exact_iv(f):
    return iv.mpf(f.numerator)/f.denominator

def h(z):
    return -z*iv.ln(z)-(1-z)*iv.ln(1-z)

def delta(pf,uf,x,m):
    p,u=map(exact_iv,(pf,uf))
    s=1-p*m
    d=x*(p*s-u-p*p*x)
    lam=2*d/(s+iv.sqrt(s*s-4*d))
    return s*(h(p*x/s)-h(lam/s))

def bound(theta,degree,lo,hi):
    x,m,eta,err=probabilities(theta,degree)
    def interval(v):
        return exact_iv(v)+iv.mpf([-1,1])*exact_iv(err)
    x,m=interval(x),interval(m)
    d=delta(F(1,10),F(9,100),x,m)-delta(F(1,2),F(49,400),x,m)
    assert exact_iv(F(lo))<d and d<exact_iv(F(hi)),(theta,d)
    return [theta,degree,f'{float(eta):.12g}',str(d),lo,hi]

def main():
    iv.dps=65
    with (Path(__file__).parent/'sign_certificate.csv').open('w') as file:
        w=csv.writer(file)
        w.writerow(['theta','Taylor_degree','state_norm_error_approx','interval_evaluation','gap_lo','gap_hi'])
        d0=h(exact_iv(F(1,10)))+h(exact_iv(F(3,20)))-iv.ln(2)
        assert exact_iv(F(54,1000))<d0 and d0<exact_iv(F(55,1000))
        w.writerow([0,0,0,str(d0),'0.054','0.055'])
        for args in [(5,90,'-0.000979','-0.000977'),(8,110,'0.002030','0.002034')]:
            row=bound(*args)
            w.writerow(row)
            print(row)
if __name__=='__main__':
    main()
