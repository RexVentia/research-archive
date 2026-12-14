"""Exact Taylor coefficient of the actual one-site determinant at both dense tilts."""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import csv
import numpy as np

def exact(max_order,site,p):
    N=max_order;rows=np.arange(1<<N,dtype=int)
    flips=[]
    for j in range(N-1):
        flips.append(rows ^ ((((rows>>j)^(rows>>(j+1)))&1)*(3<<j)))
    diag=(2*(rows&1)+N-1).astype(object)
    v=np.ones(1<<N,dtype=object); seq=[v]
    for k in range(max_order):
        w=diag*v
        for flip in flips:w-=v[flip]
        v=w;seq.append(v)
    no=rows[(rows&(1<<site))==0];yes=no|(1<<site)
    nm,dd=p.numerator,p.denominator
    weights=np.array([nm**int(j).bit_count()*(dd-nm)**(N-1-int(j).bit_count()) for j in no],dtype=object)
    denom=dd**(N-1)
    def products(aa,bb):
        series=[]
        for k in range(max_order+1):
            val=Q(0)
            for i in range(k+1):
                integer=int(np.sum(weights*seq[i][aa]*seq[k-i][bb]))
                val+=Q((-1)**i*integer,denom*2**k*factorial(i)*factorial(k-i))
            series.append(val)
        return series
    aa,bb,ab=products(no,no),products(yes,yes),products(no,yes)
    for k in range(max_order+1):
        val=p*(1-p)*sum(aa[j]*bb[k-j]-ab[j]*ab[k-j]*(-1)**j for j in range(k+1))
        if val:
            assert k%2==0
            return k,val*(-1)**(k//2)
    raise RuntimeError("No leading term")
if __name__=='__main__':
    data=[]
    for d in range(5):
        r=max(1,d);s=2*r+4
        for p in (Q(1,2),Q(1,4)):
            k,a=exact(s,d,p)
            expected=4*(p*(1-p))**2/(4**r*factorial(r+2)**2)
            assert (k,a)==(s,expected)
            data.append((d,p,s,str(a)))
    with Path(__file__).with_name('mixedness_coefficients.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('site','occupation','first_nonzero_power','exact_coefficient'));w.writerows(data)
    print(data)
