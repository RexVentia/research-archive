"""Collect all checked nodes theta=40..75, then rank outward upper endpoints."""
from fractions import Fraction as F
from multiprocessing import Pool
from pathlib import Path
from functools import lru_cache
import os,csv,sys
import decide as q
from local_bounds import strang,local_strang,verify_commutators
from summarize import outward
here=Path(__file__).parent
@lru_cache(maxsize=None)
def counter(p,n,s,r): return q.rows(p,n,s,r)
def calc(traj):
    n,s,r,d,first,last=traj
    A=counter(2,n,s,r);B=counter(1,n,s,r)
    out=[]
    for i in range(first,last+1):
        t=F(i,2)
        if t not in A or t not in B:continue
        for mode,method in [('whole',strang),('local',local_strang)]:
            q.strang=method
            a,aa=q.asym(A[t],n,s,d);b,bb=q.asym(B[t],n,s,d)
            out.append([mode,n,s,r,d,str(t),outward(a-bb,False),outward(aa-b,True),outward(q.radius(A[t],n,s),True),outward(q.radius(B[t],n,s),True)])
    return out
cols=('split_bound','N','steps_per_unit','rank','d','theta','G_lo','G_hi','error_A','error_B')
if __name__=='__main__':
    verify_commutators()
    first,last=map(int,sys.argv[1:3])
    tasks=[(n,s,r,d,first,min(2*t,last)) for n,s,r,t,ds in [(70,112,32,54,range(15,17)),(92,136,36,75,range(15,23))] for d in ds if first<=min(2*t,last)]
    with Pool(min(4,len(tasks))) as pool:
        found=[x for group in pool.map(calc,tasks) for x in group]
    with (here/f'nodes_{first}_{last}.csv').open('w') as f:
        w=csv.writer(f); w.writerow(cols);w.writerows(found)
    files=list(here.glob('nodes_[0-9]*.csv'))
    merged={}
    for file in files:
        for row in csv.DictReader(file.open()):
            k=tuple(row[c] for c in ('split_bound','N','d','theta'));merged[k]=row
    best={}
    for row in merged.values():
        k=tuple(row[c] for c in ('split_bound','N','d'))
        if k not in best or F(row['G_hi'])<F(best[k]['G_hi']):best[k]=row
    with (here/'certificates.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        for row in sorted(best.values(),key=lambda x:(int(x['N']),int(x['d']),x['split_bound'])):
            w.writerow(row)
            if F(row['G_hi'])<0:print(*(row[x] for x in ('split_bound','N','d','theta','G_hi')))
