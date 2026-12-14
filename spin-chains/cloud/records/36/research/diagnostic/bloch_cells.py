"""Certified Bloch caps. The construction and rounding follow study/order_cert.py."""
import os
from functools import cache
from fractions import Fraction as F
from pathlib import Path
import sys
evidence = Path(os.environ.get("XXX_EVIDENCE", str(Path(__file__).resolve().parent.parent / "latest_evidence"))).resolve()
sys.path.insert(0, str(evidence / "study"))
from order_cert import up, down, sqrtb, select, vol, amin, amax, clip, arc_interval
use_refined_time_bound = True
@cache
def cells_for_state(p,t,d,half,pieces):
    if use_refined_time_bound:
        from retime import choose
        e,name,row,_=choose(p,t,d)
        n=114
    else:
        name,n,row,e=select(p,t,d,True)
    e=up(e+half*sqrtb(F(p,4)*(1-F(p,4)))[1])
    volume=up(vol(n,d,(t+half).__ceil__(),p))
    assert e<F(1,4)
    radius=2*e
    z=1-2*F(row['y'+str(d)])
    b=2*F(row['u'+str(d)])
    tol=F(2,10**6)
    zl=max(F(-1),down(z-tol));zh=min(F(1),up(z+tol))
    bl=clip(down(b-tol));bh=clip(up(b+tol))
    r0l=down(sqrtb(1-amax(zl,zh)**2)[0])
    r0h=up(sqrtb(1-amin(zl,zh)**2)[1])
    ch=clip(up(sqrtb(max(F(0),1-amin(zl,zh)**2-bl**2))[1]))
    cl=clip(down(sqrtb(max(F(0),1-amax(zl,zh)**2-bh**2))[0]))
    al,ah=arc_interval(bl,bh,e)
    centers=(max(-1,zl-radius),min(1,zh+radius))
    cells=[]
    for j in range(pieces):
        l=down(centers[0]+(centers[1]-centers[0])*j/pieces)
        h=up(centers[0]+(centers[1]-centers[0])*(j+1)/pieces)
        rlo=down(sqrtb(1-amax(l,h)**2)[0])
        rhi=up(sqrtb(1-amin(l,h)**2)[1])
        dz=max(F(0),l-zh,zl-h)
        dr=max(F(0),rlo-r0h,r0l-rhi)
        budget=radius**2-dz**2-dr**2
        if budget<0: continue
        rad=up(sqrtb(max(F(0),radius**2-dz**2))[1])
        low=max(F(0),al,bl-rad)
        high=min(F(1),ah,bh+rad,rhi)
        if rlo*r0l:
            k=max(F(-1),1-budget/(2*rlo*r0l))
            if k>=0:
                sine=up(sqrtb(1-k*k)[1])
                low=max(low,rlo*(bl*k/r0h-ch*sine/r0l))
                if bh/r0l<k:
                    high=min(high,rhi*(bh*k/r0l+ch*sine/r0l))
                # If input direction can reach the maximum, rhi already bounds it.
        if low>high: continue
        low=clip(down(low)-2*volume); high=clip(up(high)+2*volume)
        tl=max(-1,l-2*volume);th=min(1,h+2*volume)
        sm=amin(tl,th)**2;sx=amax(tl,th)**2
        assert sx<1
        u0,u1=low**2,high**2
        cells.append(((u0,u1),(u0/(1-sm),min(1,u1/(1-sx))),
                      (u0/(1+th),u1/(1+tl)),(u0/(1-tl),u1/(1-th)),
                      (sm,sx),(u0/(1-sm/3),u1/(1-sx/3)),
                      (sm+u0,min(1,sx+u1))))
    assert cells
    return cells
