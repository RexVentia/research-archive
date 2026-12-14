"""Tight brackets for the three certified simple roots at site nine."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import csv
from unique_roots import read,REGIONS,sub,nodes,lagrange,entropy_impurity,derivative_bound,decimal_outward
here=Path(__file__).resolve().parent
def run():
    tabs=read(2),read(4);ee=[derivative_bound(p) for p in (F(1,2),F(1,4))]
    weights=[lagrange(i) for i in range(4)];out=[]
    for t0,t1,direction in REGIONS:
        before=[];after=[]
        for k in range(int(1024*t0),int(1024*t1)+1):
            t=F(k,1024);i=(8*t+F(1,2)).__floor__();center=F(i,8);start=center-F(1,4)
            x=2*(t-start)
            w=[sum(ak*x**n for n,ak in enumerate(a)) for a in weights]
            eps=abs(prod(x-xi for xi in nodes))*F(1,16*24)
            vals=[]
            for tab,e in zip(tabs,ee):
                rr=[tab[start+xi/2] for xi in nodes];bds=[]
                for j,dia in ((0,4),(2,2)):
                    lo=sum(wi*(r[j] if wi>=0 else r[j+1]) for r,wi in zip(rr,w))-eps*e*dia
                    hi=sum(wi*(r[j+1] if wi>=0 else r[j]) for r,wi in zip(rr,w))+eps*e*dia
                    bds.append((max(0,lo),min(1,hi)))
                m,z=bds;vals.append(sub(entropy_impurity((1-z[1],1-z[0])),entropy_impurity(m)))
            lo,hi=sub(vals[0],vals[1]);record=(t,decimal_outward(lo),decimal_outward(hi,True))
            if (lo>0 if direction<0 else hi<0):before.append(record)
            if (hi<0 if direction<0 else lo>0):after.append(record)
        a,b=before[-1],after[0];assert a[0]<b[0]
        out.append((*a,*b));print(*out[-1])
    with (here/'root_locations.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('theta_lo','G_lower_at_lo','G_upper_at_lo','theta_hi','G_lower_at_hi','G_upper_at_hi'));w.writerows(out)
if __name__=='__main__':run()
