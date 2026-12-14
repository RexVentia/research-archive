"""Resource conversion bounds for the original two uniform preparations.
Input is the tree inside XXX_Reversal_Evidence_II.zip (set XXX_BASE if needed).
All enclosures use fractions and outward-directed integer square roots.
"""
import argparse
import csv
import os
import sys
from fractions import Fraction as F
from functools import cache
from pathlib import Path

HERE=Path(__file__).resolve().parent
BASE=Path(os.environ.get('XXX_BASE',str(HERE.parent/'baseline'))).resolve()
sys.path.insert(0,str(BASE/'work'))
from windows import select, sqrtb, vol
from bell_sites import arc_interval,clip

SHARPEN=False
GRID=10**10
def down(x): return F(x.numerator*GRID//x.denominator,GRID)
def up(x): return -down(-x)
def amin(l,h): return max(F(0),l,-h)
def amax(l,h): return max(abs(l),abs(h))
def decimal(x):
    k=int(x*GRID)
    return ('-' if k<0 else '')+str(abs(k)//GRID)+'.'+str(abs(k)%GRID).zfill(10)
@cache
def cap(p,t,d,half,pieces):
    if SHARPEN:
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
    return [(down(min(c[i][0] for c in cells)),up(max(c[i][1] for c in cells))) for i in range(7)]
def witnesses(d,t,half,pieces):
    a=cap(2,t,d,half,pieces);b=cap(1,t,d,half,pieces)
    out=[up(a[k][1]-b[k][0]) for k in range(4)]
    w1=up(a[0][1]*(1-b[4][0])-b[0][0]*(1-a[4][1]))
    # W1 = (1-s_A)(1-s_B) * difference of normalized coherences.
    den=(1-a[4][1])*(1-b[4][1]) if out[1]<0 else (1-a[4][0])*(1-b[4][0])
    w1=min(w1,up(den*out[1]))
    return out+[w1]
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--pieces',type=int,default=32)
    parser.add_argument('--sites',default='18,19,20,21,22,23,24,25,26,27,28')
    parser.add_argument('--times',default='117,497/4,265/2,135')
    parser.add_argument('--half',type=F,default=F(1,2048))
    parser.add_argument('--begin',type=F);parser.add_argument('--end',type=F)
    parser.add_argument('--step',type=F,default=F(1,24))
    parser.add_argument('--output',default='test.csv')
    parser.add_argument("--sharpen",action="store_true")
    args=parser.parse_args()
    global SHARPEN
    SHARPEN=args.sharpen
    ts=list(map(F,args.times.split(',')))
    if args.begin is not None:
        assert args.end>=args.begin and ((args.end-args.begin)/args.step).denominator==1
        ts=[args.begin+k*args.step for k in range(int((args.end-args.begin)/args.step)+1)]
    with Path(args.output).open('w',newline='') as stream:
        w=csv.writer(stream);w.writerow(['d','theta','halfwindow','uA_minus_uB_upper','normalized_upper','u_over_1_plus_z_upper','u_over_1_minus_z_upper','W1_upper'])
        for t in ts:
            for d in map(int,args.sites.split(',')):
                try: vals=witnesses(d,t,args.half,args.pieces)
                except ValueError as exc:
                    if 'empty sequence' in str(exc): continue
                    raise
                w.writerow([d,str(t),str(args.half),*(decimal(x) for x in vals)])
            stream.flush()
if __name__=='__main__': main()
