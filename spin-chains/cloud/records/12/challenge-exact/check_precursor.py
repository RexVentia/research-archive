"""Exact physical-basis time derivatives vs tilted-basis graph formulas."""
from fractions import Fraction as F
from math import comb,factorial
import csv
from pathlib import Path
import numpy as np

def populations(d,geometry,p):
    # Active endpoints one bond beyond d, at least two bonds to the left of
    # an interior field. Only the two named low orders are checked.
    origin=0 if geometry=='half' else 2
    N=origin+d+3
    states=np.arange(1<<N)
    mark=((states>>origin)&1).astype(object)
    site=origin+d
    obs=(states>>site)&1
    pairs=[]
    for j in range(N-1):
        ix=states[((states>>j)^(states>>(j+1)))&1==1]
        pairs.append((ix,ix^(3<<j)))
    maxn=d+2
    coeff=[np.ones(len(states),dtype=object)]
    for n in range(maxn):
        v=coeff[-1]
        nxt=2*mark*v
        for ix,iy in pairs:
            nxt[ix]+=v[ix]-v[iy]
        coeff.append(nxt)
    a=p.numerator;b=p.denominator
    measure=np.array([a**int(i).bit_count()*(b-a)**(N-int(i).bit_count()) for i in states],dtype=object)
    weights=measure*obs
    ans=[]
    for n in range(maxn+1):
        if n%2:
            ans.append(F(0));continue
        num=0
        for k in range(n+1):
            sg=(-1)**((k-n//2)%2)
            num+=sg*comb(n,k)*np.sum(weights*coeff[k]*coeff[n-k])
        ans.append(F(num,2**n*factorial(n)*b**N))
    return ans

def main():
    p=F(1,4)
    with (Path(__file__).parent/'precursor.csv').open('w') as file:
        w=csv.writer(file);w.writerow(['geometry','distance','first_nonzero_order','direct_population_coefficient','predicted_population_coefficient','gap_sign'])
        for geom in ('half','full'):
            e=F(1) if geom=='half' else F(3,2)
            for d in range(1,10):
                vals=populations(d,geom,p)
                n=d+1+(d%2==0)
                expected=2*p*(1-p)*F((-1)**(d+n//2),2**d*factorial(n))
                if d%2==0:expected*=d+e
                assert vals[0]==p and all(v==0 for v in vals[1:n]) and vals[n]==expected,(geom,d,vals[n],expected)
                w.writerow([geom,d,n,vals[n],expected,'-' if expected>0 else '+'])
if __name__=='__main__':main()
