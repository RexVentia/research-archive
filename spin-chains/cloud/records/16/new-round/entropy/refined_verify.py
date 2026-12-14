"""Refine the far-region sign using local fidelity and overlapping interpolation stencils."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import csv
from certify_fan import lagrange,bernstein,entropy_impurity
from energy_moments import derivative_bound
from xxx_certificate import decimal_outward
here=Path(__file__).resolve().parent
def read(n):
    with (here/f'refined_{n}.csv').open() as f:
        return {(F(r['time']),int(r['d'])):tuple(F(r[k]) for k in ('mixed_lo','mixed_hi','axial2_lo','axial2_hi')) for r in csv.DictReader(f)}
@lru_cache(None)
def coef(i,level):return [bernstein(lagrange(k),F(3,8)+F(i,4*level),F(1,4*level)) for k in range(4)]
def intervals(matrices,L,err):
    bds=[]
    for k in range(4):
        coeff=[v[k] for v in L]
        a=sum(c*(a if c>=0 else b) for c,(a,b) in zip(coeff,matrices))
        b=sum(c*(b if c>=0 else a) for c,(a,b) in zip(coeff,matrices))
        bds.append((a,b))
    return max(0,min(a for a,b in bds)-err),min(1,max(b for a,b in bds)+err)
def run():
    tabs=[read(2),read(4)]
    es=[derivative_bound(p)*F(9,4096)*F(1,2)**4/24 for p in (F(1,2),F(1,4))]
    dets=(10,11,12,15,16,17,18)
    rows=[]; minima={}
    worst=None
    for d in dets:
        for k in range(96,161):
            mid=F(k,8);ts=[mid+F(j,16) for j in (-3,-1,1,3)]
            data=[[t[k,d] for k in ts] for t in tabs]
            def cover(i,level):
                t=mid-F(1,16)+F(i,8*level);b=t+F(1,8*level)
                if t<12 or b>20:return
                L=coef(i,level);v=[]
                for inp,err in zip(data,es):
                    m=intervals([r[:2] for r in inp],L,4*err);z=intervals([r[2:] for r in inp],L,2*err)
                    S=entropy_impurity(m);D=entropy_impurity((1-z[1],1-z[0]))
                    v.append((D[0]-S[1],D[1]-S[0]))
                lo,hi=v[0][0]-v[1][1],v[0][1]-v[1][0]
                if lo<F(1,1000) and level<64:
                    cover(2*i,2*level);cover(2*i+1,2*level)
                else:
                    rows.append((d,t,b,decimal_outward(lo),decimal_outward(hi,True)))
                    if d not in minima or lo<minima[d][0]:minima[d]=lo,t
            for i in range(4):cover(i,4)
        print(d,decimal_outward(minima[d][0]),minima[d][1],flush=True)
    with (here/'refined_cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('site','from_theta','to_theta','G_lower','G_upper'));w.writerows(rows)
    with (here/'refined_summary.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('site','uniform_G_lower','worst_cell_start'))
        for d in dets:w.writerow((d,decimal_outward(minima[d][0]),minima[d][1]))
if __name__=='__main__':run()
