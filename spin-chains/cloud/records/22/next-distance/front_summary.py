"""Summarize the complete half-time grid; replay chosen nodes under independent bounds."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import csv,sys
from tables import load,scan,c,fine_asym,modes
from energy import sqceil
ROOT=Path(__file__).parent
def read(mode):
    seen={}
    for file in sorted(ROOT.glob(f'nodes_{mode}_*.csv')):
        for r in csv.DictReader(file.open()):
            d=int(r['d']);t=F(r['theta'])
            if (d,t) in seen:raise RuntimeError(f'duplicate {d},{t}')
            seen[d,t]=r
    return seen
def main():
    data=read('charge');limit=F(sys.argv[1])
    times=[F(k,2) for k in range(1,int(2*limit)+1)]
    summary=[];checks=[];last=19
    for d in range(20,28):
        vals=[data[d,t] for t in times]
        neg=[r for r in vals if F(r['G_upper'])<0]
        best=min(vals,key=lambda r:F(r['G_upper']))
        first=neg[0] if neg else None
        summary.append([d,len(vals),first['theta'] if first else '',first['G_lower'] if first else '',first['G_upper'] if first else '',best['theta'],best['G_lower'],best['G_upper']])
        if first and d==last+1:last=d
        if first and d<=last:
            for mode in ['energy','prior']:
                for r in ([first,best] if first!=best else [first]):
                    t=F(r['theta']);checks.extend(scan('Anew','Bnew',t,t,d,d,mode,120))
    def save(name,head,rows):
        with (ROOT/name).open('w') as f:
            w=csv.writer(f);w.writerow(head);w.writerows(rows)
    save('front_summary.csv',['d','node_count','first_certified_node','first_G_lower','first_G_upper','lowest_upper_at','G_lower','G_upper'],summary)
    save('independent_checks.csv',['A','B','split','d','theta','G_lower','G_upper','E_A_upper','E_B_upper'],checks)
    if last<21:return
    c.split=lru_cache(maxsize=None)(modes['charge'])
    for stop in range(21,last+1):
        ds=list(range(20,stop+1))
        t=min(times,key=lambda s:max(F(data[d,s]['G_upper']) for d in ds))
        @lru_cache(maxsize=None)
        def bounds(q):
            out=[]
            for d in ds:
                inter=[]
                for name in ['Anew','Bnew']:
                    n,s,rr=load(name);p=F(rr[t]['p'])
                    inter.append(fine_asym(rr[t],n,s,d,extra=q*sqceil(p*(1-p)),pieces=120))
                l,h=inter[0];u,v=inter[1];out.append((c.outlo(l-v),c.outhi(h-u)))
            return out
        if max(b for a,b in bounds(F(0)))>=0:continue
        lo=0;hi=101
        while hi-lo>1:
            mid=(lo+hi)//2
            if max(b for a,b in bounds(F(mid,1000)))<0:lo=mid
            else:hi=mid
        # Explicit outward grid; if only a smaller window fits, search 1e-4 grid.
        rad=F(lo,1000)
        if not rad:
            for i in range(1,10):
                if max(b for a,b in bounds(F(i,10000)))<0:rad=F(i,10000)
                else:break
        save(f'common20_{stop}.csv',['d','center','halfwidth','G_lower','G_upper'],[[d,t,rad,*iv] for d,iv in zip(ds,bounds(rad))])
if __name__=='__main__':main()
