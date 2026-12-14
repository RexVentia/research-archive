"""Independent enclosure from mass moments and a global qubit fidelity inequality."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import csv
import sys
here=Path(__file__).resolve().parent
data=here.parent/'challenge-distance'
sys.path.insert(0,str(data))
from xxx_certificate import increasing_entropy as entropy, sqrt_bounds, decimal_outward as fmt
def one(path,p,factor):
    records=defaultdict(list)
    with path.open() as raw:
        for row in csv.DictReader(raw):records[int(row['step']),int(row['d'])].append(row)
    results={}
    for key,rows in records.items():
        assert sorted(int(r['n']) for r in rows)==list(range(len(rows)))
        e={int(r['error_grid']) for r in rows};assert len(e)==1
        eps=F(e.pop(),2**46);assert 0<=eps<F(1,4)
        w=4*p*(1-p)
        sums=[sum(w**int(r['n'])*int(r[label]) for r in rows) for label in ('mass','occ','wr','wi')]
        mass,n,re,im=sums
        assert mass>0; n,re,im=n/mass,re/mass,im/mass
        pop=p+(1-2*p)*n+w*re
        r2=(1-2*n)**2+4*w*(re*re+im*im)
        assert 0<=pop<=1 and 0<=r2<=1
        root=sqrt_bounds(r2);lamlo=max(F(0),(1-root[1])/2);lamhi=(1-root[0])/2
        sd=entropy(min(pop,1-pop),min(pop,1-pop)); sm=entropy(lamlo,lamhi)
        radius=factor*eps
        results[key]=(sd[0]-sm[1]-radius,sd[1]-sm[0]+radius)
    return results
def main():
    from universal_lipschitz import main as certify_global
    certify_global()
    a,b=one(data/'train_p4.csv',F(1,2),F(21,10)),one(data/'train_p2.csv',F(1,4),F(21,10))
    A,B=one(data/'train_p4.csv',F(1,2),F(147,100)),one(data/'train_p2.csv',F(1,4),F(147,100))
    rows=[]
    for k in sorted(a.keys()&b.keys()):
        lo,hi=a[k][0]-b[k][1],a[k][1]-b[k][0]
        rows.append((str(F(k[0],4)),k[1],fmt(lo),fmt(hi,True),fmt(A[k][0]-B[k][1]),fmt(A[k][1]-B[k][0],True)))
    with (here/'coarse_enclosures.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('t','d','coarse_gap_lo','coarse_gap_hi','improved_gap_lo','improved_gap_hi'));w.writerows(rows)
    print(rows)
if __name__=='__main__':main()
