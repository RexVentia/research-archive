"""Resolve the first cell with an inconclusive minimum to a 1/65536 time mesh."""
import csv,sys
from fractions import Fraction as F
from confirm import branch,calculate,core,folder

def certify(d):
    fn=folder/f'prefix{d}_final.csv'
    rows=list(csv.DictReader(fn.open()))
    bad=next(r for r in rows if F(r['G_lower'])<=0)
    l,t=map(F,(bad['left'],bad['right']));K=F(bad['G2_upper']);h=t-l
    a,b=branch(75,2),branch(75,1)
    u,v=[F(str(calculate(a,b,x,d,F(0),900)[3])) for x in (l,t)]
    slope=(v-u)/h;vol=F(bad['volume_padding']);H=2**16
    def lo(right):
        at=max(F(0),min(right,h/2-slope/K))
        return u+slope*at-K*at*(h-at)/2-vol
    low,high=0,int(h*H)+1
    while low+1<high:
        mid=(low+high)//2
        if lo(F(mid,H))>0:low=mid
        else:high=mid
    end=l+F(low,H)
    return d,l,end,u,v,K,core.outward(lo(end-l),False)
if __name__=='__main__':
    with (folder/'prefix_border.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','left','right','left_node_lower','next_node_lower','G2_upper','G_lower'])
        for d in map(int,sys.argv[1:]):
            row=certify(d);w.writerow(row);f.flush();print(row)
