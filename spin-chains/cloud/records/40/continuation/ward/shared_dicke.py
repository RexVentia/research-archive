"""Independent integer certificate for a single fixed preparation and both reweightings."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import csv
from fixed_dicke import integer_polynomial, grouped_signals, enclose_asymmetry, decimal
def exact_case():
    n,k,m,d,t=300,120,14,1,F(5,2)
    r=m+1; degree=92
    x,re,im,den=integer_polynomial(m,t,degree)
    groups=grouped_signals(m,d,x,re,im)
    canonical=comb(n,k)
    norm=den**2
    tail=t**r/factorial(r)/(1-t/(r+1))
    taylor=(t*m/2)**(degree+1)/factorial(degree+1)
    caps=[];result=[]
    for p in (F(1,2),F(1,4)):
        binomial=lambda j:p**j*(1-p)**(r-j)
        hyper=lambda j:F(comb(n-r,k-j),canonical)
        weights=[binomial(j)/hyper(j) for j in range(r+1)]
        maximum=max(weights)
        y=F(0);cr=F(0);ci=F(0)
        prod_y=F(0);prod_r=F(0);prod_i=F(0)
        for s,(_,mass,br,bi,_,_) in enumerate(groups):
            # Sum both occupations of the unchanged reference spin for n_d.
            wy=hyper(s)*weights[s]+hyper(s+1)*weights[s+1]
            wc=hyper(s+1)*weights[s+1]
            y+=mass*wy/norm;cr+=br*wc/norm;ci+=bi*wc/norm
            prod_y+=mass*p**s*(1-p)**(m-s)/norm
            if s<m:
                z=p**s*(1-p)**(m-1-s)/norm
                prod_r+=br*z;prod_i+=bi*z
        c2=p*(1-p)
        assert y==prod_y and cr==c2*prod_r and ci==c2*prod_i
        u=(cr*cr+ci*ci)/c2
        # max W times the pure-state error safely covers both expectations.
        state_error=maximum*(tail+taylor)
        interval=enclose_asymmetry(y,u,F(2) if p==F(1,2) else F(7,3),state_error)
        caps.append(interval['asymmetry'])
        for name,(lo,hi) in interval.items():
            result.append((n,k,m,d,str(t),str(p),name,decimal(lo,9),decimal(hi,9,True)))
    lo,hi=caps[0][0]-caps[1][1],caps[0][1]-caps[1][0]
    assert hi<0
    result.append((n,k,m,d,str(t),'A-B','gap',decimal(lo,9),decimal(hi,9,True)))
    path=Path(__file__).resolve().parent/'shared_dicke.csv'
    with path.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('N','k','active','site','theta','p','quantity','lower','upper'));w.writerows(result)
    print('shared finite sector directly certified',result[-1],flush=True)
if __name__=='__main__':exact_case()
