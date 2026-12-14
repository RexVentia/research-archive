"""Combine independent outward enclosures and extract time-ordered sign witnesses."""
from fractions import Fraction as F
from pathlib import Path
import csv
import decide as c
here=Path(__file__).resolve().parent
params=[(70,112,32,16),(92,136,36,22)]
intervals={}
for n,s,rank,max_site in params:
    ar=c.rows(2,n,s,rank);br=c.rows(1,n,s,rank)
    for t in sorted(ar.keys()&br.keys()):
        if t<32: continue
        for d in range(15,max_site+1):
            alo,ahi=c.asym(ar[t],n,s,d);blo,bhi=c.asym(br[t],n,s,d)
            lo,hi=alo-bhi,ahi-blo
            l,h=intervals.get((d,t),(F(-1),F(1)))
            assert max(lo,l)<=min(hi,h)
            intervals[d,t]=max(lo,l),min(hi,h)
def string(q,upper):
    denom=10**7
    val=(-((-q.numerator*denom)//q.denominator)) if upper else q.numerator*denom//q.denominator
    return ('-' if val<0 else '')+str(abs(val)//denom)+'.'+str(abs(val)%denom).zfill(7)
with (here/'combined_signs.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(('d','time','gap_lower','gap_upper'))
    for (d,t),(l,h) in sorted(intervals.items()): w.writerow((d,str(t),string(l,False),string(h,True)))
for d in range(15,23):
    rs=[(t,*v) for (j,t),v in sorted(intervals.items()) if j==d]
    if not rs:continue
    signs=[(t,1 if l>0 else -1) for t,l,h in rs if l>0 or h<0]
    events=[item for i,item in enumerate(signs) if not i or item[1]!=signs[i-1][1]]
    r=min(rs,key=lambda x:x[2]); print(d,'witness',r[0],string(r[1],False),string(r[2],True),'alternate',events,flush=True)
