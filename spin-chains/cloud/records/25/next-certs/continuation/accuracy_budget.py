"""Conditional margins on the reported six-field rows. Input rounding padding 1e-11."""
import csv,gzip,math
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parents[1]
eta=F(1,10**11)
def sqrtlo(x):
    return F(math.isqrt(x.numerator*10**28//x.denominator),10**14)
parents={int(r['site']):F(r['m_hi']) for r in csv.DictReader((root/'next-shell/refined_sites.csv').open())}
def load(file):
    with gzip.open(file,'rt') as f:return {int(r['d']):(F(r['occupation']),F(r['small_eigenvalue'])) for r in csv.DictReader(f) if F(r['theta'])==200 and 14<=int(r['d'])<=27}
def binary_budget(e,c,threshold):
    def score(delta):
        a=max(F(0),e-delta);b=max(F(0),c-delta)
        return a*(1-a)+b*b-F(1,4)-threshold
    lo,hi=0,500000
    while hi-lo>1:
        mid=(hi+lo)//2
        if score(F(mid,10**6))>0:lo=mid
        else:hi=mid
    return lo
def calc():
    rows=[]
    for path in sorted((root/'horizon-front').glob('*_p50.csv.gz')):
        a=load(path);b=load(path.with_name(path.name.replace('p50','p25')))
        for d in sorted(a):
            e=max(F(0),a[d][1]-eta)
            y,l=b[d]
            bvar=min(z*(1-z) for z in [y-eta,y+eta])
            c=sqrtlo(max(F(0),bvar-(l+eta)*(1-l-eta)))
            pr=max(7,min(13,d//2))
            rows.append((path.name.split('_p50')[0],d,pr,float(e),float(c),binary_budget(e,c,0),binary_budget(e,c,parents[pr])))
    with Path(__file__).with_name('budget200.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(('trajectory','d','parent','e_A_lower','c_B_lower','sign_budget_millionths','gain_budget_millionths'));w.writerows(rows)
    for j in [-2,-1]:
        print(min(rows,key=lambda r:r[j]));print(max(min(r[j] for r in rows if r[0]==n) for n in {r[0] for r in rows}))
if __name__=='__main__':calc()
