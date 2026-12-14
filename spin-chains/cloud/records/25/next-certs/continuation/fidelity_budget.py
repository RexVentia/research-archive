"""Sufficient true-to-reported qubit purified distances for the shell and parent signs."""
import csv
from fractions import Fraction as F
from pathlib import Path
from accuracy_budget import load,parents,root,eta,sqrtlo
def sqrtup(x):
    return sqrtlo(x)+F(1,10**14)
def coordinate_cap(b,delta):
    return max(0,b*(1-2*delta**2)-sqrtup(1-b*b)*2*delta*sqrtup(1-delta**2))
def threshold(a,b,parent):
    def positive(n):
        e=F(n,10**6)
        return (coordinate_cap(a,e)**2+coordinate_cap(b,e)**2-1)/4>parent
    lo,hi=0,200000
    while hi-lo>1:
        mid=(hi+lo)//2
        if positive(mid):lo=mid
        else:hi=mid
    return lo
def calc():
    rows=[]
    for path in sorted((root/'horizon-front').glob('*_p50.csv.gz')):
        a=load(path);b=load(path.with_name(path.name.replace('p50','p25')))
        for d in sorted(a):
            lam=max(F(0),a[d][1]-eta)
            coordA=2*sqrtlo(lam*(1-lam))
            y,l=b[d]
            v=min(z*(1-z) for z in [y-eta,y+eta])
            coordB=2*sqrtlo(max(0,v-(l+eta)*(1-l-eta)))
            pr=max(7,min(13,d//2))
            rows.append((path.name.split('_p50')[0],d,pr,threshold(coordA,coordB,0),threshold(coordA,coordB,parents[pr])))
    out=Path(__file__).with_name('fidelity200.csv');o=out.open('w',newline='');w=csv.writer(o);w.writerow(('trajectory','child','parent','sign_budget_millionths','gain_budget_millionths'));w.writerows(rows);o.close()
    for j in [-2,-1]:
        print(min(rows,key=lambda r:r[j]));print(max((min(r[j] for r in rows if r[0]==n),n) for n in {r[0] for r in rows}))
if __name__=='__main__':calc()
