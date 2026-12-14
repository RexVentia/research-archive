"""Outward dyadic-shell witness bounds. Run after sweep.py for preparations 1/4,2/4."""
import csv
import sys
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import isqrt
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'shortpaper-d15'))
import bell_sites as b
import decide as c
N,S,R=72,144,36
def load(p):
    return {F(x['t']):x for x in csv.DictReader((HERE/f'run_{p}_{N}_{S}_{R}.csv').open())}
def shell(t):
    return tuple(j for j in range(23) if 4*t<=(2*j+1)**2<=16*t)
def low_L(box):
    """Exact min of concave witness on a box, with two-state chain dynamic programming."""
    n=len(box)
    weight=F(10*(n-1)*(2*n-1),6*n)
    prev={x:x/n for x in box[0]}
    for pair in box[1:]:
        prev={y:y/n+min(v-weight*(y-x)**2 for x,v in prev.items()) for y in pair}
    return min(prev.values())-F(1,40)
def endpoints(l,h):
    # simplify to denominators of 1e7, outwards
    return F(b.outward(l,False)),F(b.outward(h,True))
def margins(a,bb,ds,dt):
    return [endpoints(*b.bounds(a,bb,d,N,S,dt)) for d in ds]
def verify(t,a,bb,extra=F(0)):
    ds=shell(t)
    box=margins(a,bb,ds,extra)
    return [str(t),ds[0],ds[-1],b.outward(extra,True),b.outward(min(x for x,_ in box),False),b.outward(low_L(box),False),b.outward(c.radius(a,N,S),True),b.outward(c.radius(bb,N,S),True)]
def main():
    aa,bb=load(2),load(1)
    with (HERE/'certificates.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['theta','d_first','d_last','dt','m_min_lo','L_lo','E_A_hi','E_B_hi'])
        for t in sorted(aa.keys()&bb.keys()):
            if t<15 and t not in (3,12):continue
            for dt in (F(0),F(1,100),F(1,40)):
                w.writerow(verify(t,aa[t],bb[t],dt))
    for t in [25,30,32,40,45,50]:
        if t in aa and t in bb:
            print(verify(F(t),aa[t],bb[t]))
if __name__=='__main__':main()
