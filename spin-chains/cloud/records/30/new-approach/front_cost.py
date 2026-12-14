"""Sharp single-site cost of an ordering reversal in units of tilted excitations."""
from fractions import Fraction as Q
from pathlib import Path
import sys,csv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'next-certs'/'shortpaper-d15'))
from decide import entropy,sqrtb,floorD,ceilD
from functools import cache

@cache
def hb(q):
    return entropy(floorD(q))[0],entropy(ceilD(q))[1]

@cache
def b_entropy(b):
    # Maximal entropy asymmetry of the B qubit at distance cost b, for b in this range.
    lo,hi=sqrtb(3*b*(1-b))
    y=Q(1,4)+b/2
    assert y+hi/2<Q(1,2)
    return hb(y+lo/2)[0],hb(y+hi/2)[1]

def check():
    budget=Q('0.01830500')
    intervals=[(Q(0),budget)]
    count=0;mindepth=Q(1)
    while intervals:
        l,r=intervals.pop()
        g=hb(Q(1,2))[0]-hb(budget-l)[1]-b_entropy(r)[1]
        if g>0:
            count+=1;mindepth=min(mindepth,g)
        else:
            assert r-l>Q(1,10**11)
            m=(l+r)/2
            intervals.extend(((l,m),(m,r)))
    cap=Q('0.01830502')
    b=Q('0.00629025');a=cap-b
    up=hb(Q(1,2))[1]-hb(a)[0]-b_entropy(b)[0]
    assert up<0
    print('lower,upper,certified_cells,least_positive_cell_gap,witness_G_upper')
    print(f'{float(budget):.8f},{float(cap):.8f},{count},{float(mindepth):.12g},{float(up):.12g}')
if __name__=='__main__':check()
