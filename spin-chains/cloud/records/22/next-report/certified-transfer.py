"""Check the sign of the scale-to-scale gain using the archived exact enclosures."""
from fractions import Fraction as Q
from pathlib import Path
import sys,csv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"next-shell"))
import verify as v
a,b=v.load(2),v.load(1)
def bounds(t):
    ds=v.shell(t)
    return dict(zip(ds,v.margins(a[t],b[t],ds,Q(0))))
def write():
    path=here/"certified-transfer.csv"
    with path.open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(("old_theta","new_theta","parent","child","parent_hi","child_lo","gain_lo"))
        for t in map(Q,("3","12","25/2")):
            p,c=bounds(t),bounds(4*t)
            for d,(lo,hi) in c.items():
                j=max(min(p),min(max(p),d//2))
                z=lo-p[j][1];assert z>0
                w.writerow([str(t),str(4*t),j,d,v.b.outward(p[j][1],True),v.b.outward(lo,False),v.b.outward(z,False)])
if __name__=="__main__":write()
