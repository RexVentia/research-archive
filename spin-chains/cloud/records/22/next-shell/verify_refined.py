"""Final refinement reads the same finite chain at time 40 and certifies its final 10 units."""
import csv
from fractions import Fraction as F
from pathlib import Path
import verify as v
import covariance as cv
import sys
sys.path.insert(0,str(v.HERE.parent/"next-distance"))
from energy import energy_strang
def coarse(p,t):
    row=v.load(p)[t]
    rem=F(row["discard_error"])+F(row["range_error"])+F(2,10**6)
    return rem+energy_strang(72,144,F(t),F(p,4))+v.c.tail(72,F(t))
def radius(p,t=50):
    n=72;s=192
    old=v.load(p)[40]
    with (v.HERE/f'run_{p}_72_192_48.csv').open() as f:
        new={F(r['t']):r for r in csv.DictReader(f)}[t]
    residual=sum(F(z[k]) for k in ('range_error','discard_error') for z in (old,new))
    return residual+F(4,10**6)+energy_strang(n,144,F(40),F(p,4))+energy_strang(n,s,F(t)-40,F(p,4))+v.c.tail(n,F(t))
def main(fine=True):
    t=50
    er=[(radius if fine else coarse)(p,t) for p in (2,1)]
    print('radius',*[v.b.outward(e,True) for e in er])
    # Record pointwise bounds from the same precision and time split regime.
    def getrow(p):
        if not fine:return dict(v.load(p)[t],pnum=p)
        with (v.HERE/f'run_{p}_72_192_48.csv').open() as f:
            return dict(next(x for x in csv.DictReader(f) if F(x['t'])==t),pnum=p)
    a,b=[getrow(p) for p in (2,1)]
    old=v.c.radius
    try:
        v.c.radius=lambda row,n,s:er[2-row['pnum']]
        pts=v.margins(a,b,v.shell(t),F(0))
    finally:v.c.radius=old
    with (v.HERE/('refined_sites.csv' if fine else 'energy_sites.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['theta','site','m_lo','m_hi'])
        for d,(lo,hi) in zip(v.shell(t),pts):w.writerow([t,d,v.b.outward(lo,False),v.b.outward(hi,True)])
    with (v.HERE/('refined_L.csv' if fine else 'energy_L.csv')).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['theta','half_width','first','last','L_center_lo','linear_error_hi','quadratic_error_hi','L_cert_lo'])
        for dt in (F(0),F(1,2048),F(1,1024),F(1,512),F(1,256),F(1,128)):
            row=cv.verify(t,dt,er,192 if fine else 144,48 if fine else 36);w.writerow(row);print(*row,flush=True)
if __name__=='__main__':main('--coarse' not in sys.argv)
