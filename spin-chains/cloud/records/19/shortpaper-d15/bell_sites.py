"""Certified signed two-copy witness values from stored amplitudes, including time windows."""
from fractions import Fraction as F
from pathlib import Path
import csv
import decide as c
def clip(x): return max(F(0),min(F(1),x))
def arc_interval(lo,hi,E):
    # A component on the positive octant of the unit sphere; its angle error ≤2 asin E.
    # Exact extremum is cos([acos x − Δ]_+), or cos(acos x+Δ) clipped from below.
    D=1-2*E*E
    sn=2*E*c.sqrtb(1-E*E)[1]
    low=clip(lo*D-c.sqrtb(1-lo*lo)[1]*sn)
    high=F(1) if hi>=D else clip(hi*D+c.sqrtb(1-hi*hi)[1]*sn)
    return low,high
def mixed_coord(r,d,E):
    y=F(r[f'y{d}']);u=F(r[f'u{d}']); a=abs(1-2*y); b=2*u; eps=F(2,10**6)
    lo=c.sqrtb(max(F(0),1-clip(a+eps)**2-clip(b+eps)**2))[0]
    hi=clip(c.sqrtb(max(F(0),1-clip(a-eps)**2-clip(b-eps)**2))[1])
    return arc_interval(lo,hi,E)
def bounds(a,b,d,n,s,dt):
    ea=c.radius(a,n,s)+dt/2
    eb=c.radius(b,n,s)+dt*c.sqrtb(F(3,16))[1]
    u=2*F(b[f'u{d}']); e=F(2,10**6)
    al,ah=mixed_coord(a,d,ea);bl,bh=arc_interval(clip(u-e),clip(u+e),eb)
    return (al*al+bl*bl-1)/4,(ah*ah+bh*bh-1)/4
def outward(x,high):
    D=10**7
    z=-((-x.numerator*D)//x.denominator) if high else x.numerator*D//x.denominator
    return ('-' if z<0 else '')+str(abs(z)//D)+'.'+str(abs(z)%D).zfill(7)
def run():
    params=(92,136,36);ar,br=(c.rows(p,*params) for p in (2,1))
    dt=F(1,200)
    with Path(__file__).with_name('bell_sites.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('theta','half_window','d','m_lower','m_upper'))
        for t in sorted(ar.keys()&br.keys()):
            if t<48:continue
            for d in range(15,23):
                l,h=bounds(ar[t],br[t],d,*params[:2],dt)
                w.writerow((str(t),str(dt),d,outward(l,False),outward(h,True)))
if __name__=='__main__': run()
