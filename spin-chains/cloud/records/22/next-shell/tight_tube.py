"""Intersect independent 6-, 8- and 10-node interval enclosures on a 1/16 time grid."""
import csv
from fractions import Fraction as F
from functools import lru_cache
import tube as t
import verify as v
from verify_refined import coarse
def run():
    old=v.c.radius
    energy= { (p,theta):coarse(p,theta) for p in (1,2) for theta in v.load(p)}
    v.c.radius=lambda row,n,s:min(old(row,n,s),energy[row['pnum'],F(row['t'])])
    a,b=v.load(2),v.load(1)
    ts=sorted(a.keys()&b.keys())
    for rows,p in ((a,2),(b,1)):
        for row in rows.values():row['pnum']=p
    ds=list(range(2,17))
    nodes={(theta,j):r for theta in ts if theta>=7 for j,r in zip(ds,v.margins(a[theta],b[theta],ds,F(0)))}
    lines=[]
    chunk=8
    for theta in ts:
        if theta<10:continue
        for i in range(chunk):
            left=theta+F(i,2*chunk);right=theta+F(i+1,2*chunk)
            sites=[j for j in ds if 4*left<=(2*j+1)**2<=16*right]
            orders=[n for n in (4,6,8,10) if theta+F(n,4)<=ts[-1]]
            if not orders:continue
            intervals=[max(t.cell(nodes,theta,j,n,chunk,i)[0] for n in orders) for j in sites]
            lines.append((left,right,sites[0],sites[-1],v.b.outward(min(intervals),False)))
    with (v.HERE/'tight_tube.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('left','right','first','last','m_lo'));w.writerows(lines)
    rs=[];start=None
    for a,b,_,_,m in lines:
        if F(m)>0:
            if start is None:start=a;w=F(m)
            w=min(w,F(m));end=b
        elif start is not None:rs.append((start,end,w));start=None
    if start is not None:rs.append((start,end,w))
    print([(float(a),float(b),float(w)) for a,b,w in sorted(rs,key=lambda z:z[1]-z[0],reverse=True)[:8]],flush=True)
if __name__=='__main__':run()
