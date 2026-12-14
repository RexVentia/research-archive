"""Rigorous mean against the uniform time measure; two moving lattice paths."""
from fractions import Fraction as F
from pathlib import Path
import csv
import numpy as np
import split_kernel as kernel
from xxx_certificate import LOG2, log_bounds, entropy_at, decimal_outward
from curvature import witness_curvature
HERE=Path(__file__).resolve().parent
TIMESTEP=16
CUTOFF=60
gamma=tuple(-4*t/15 for t in reversed(log_bounds(F(1,31))))
h0=entropy_at(F(1,32))
const=(h0[0]-F(31,256)*gamma[1],h0[1]-F(31,256)*gamma[0])
def moments(state,items,p,sites,delta):
    labels=[x for x,_ in items]
    index={x:i for i,x in enumerate(labels)}
    w=4*p*(1-p)
    top=max(x.bit_count() for x in labels)
    weights=[w.numerator**k*w.denominator**(top-k) for k in range(top+1)]
    re,im=(a.tolist() for a in state)
    mass=[weights[x.bit_count()]*(r*r+s*s) for x,r,s in zip(labels,re,im)]
    total=sum(mass)
    assert total>0
    out={}
    for d in sites:
        b=kernel.bit(d)
        occ=X=Y=0
        for j,x in enumerate(labels):
            if x&b:
                i=index[x^b]; wk=weights[x.bit_count()-1]
                occ+=mass[j]
                X+=wk*(re[i]*re[j]+im[i]*im[j])
                Y+=wk*(re[i]*im[j]-im[i]*re[j])
        q=F(occ,total)
        qphys=p*(1-q)+(1-p)*q+w*F(X,total)
        r2=(1-2*q)**2+4*w*F(X*X+Y*Y,total*total)
        rl,rh=kernel.sqrt_bounds(r2)
        axial=abs(1-2*qphys)
        assert 0<=qphys<=1 and 0<=r2<=1
        out[d]=(1-min(1,rh+2*delta)**2, 1-max(0,rl-2*delta)**2,
                max(0,axial-2*delta)**2,min(1,axial+2*delta)**2,delta)
    return out
def run():
    kernel.STEP_DEN=TIMESTEP
    kernel.asymmetry=moments
    cases={F(k,TIMESTEP): ((4,5) if k<16*TIMESTEP else (5,6)) for k in range(12*TIMESTEP+1,20*TIMESTEP,2)}
    items=kernel.configurations(CUTOFF+1,True)
    def solve(p):
        path=HERE/('moments_%d.csv'%p.denominator)
        out=kernel.certify(p,items,CUTOFF,cases,True)
        with path.open('w',newline='') as f:
            w=csv.writer(f);w.writerow(('time','d','mixed_lo','mixed_hi','axial2_lo','axial2_hi','trace_error_hi'))
            for t in sorted(out):
                for d,(ml,mh,zl,zh,err) in out[t][0].items():
                    w.writerow((t,d,decimal_outward(ml),decimal_outward(mh,True),decimal_outward(zl),decimal_outward(zh,True),decimal_outward(err,True)))
        print('Saved',path,flush=True)
    for p in (F(1,2),F(1,4)):
        solve(p)
    verify()
def verify():
    def read(den):
        with (HERE/('moments_%d.csv'%den)).open() as f:
            return {(F(r['time']),int(r['d'])):tuple(F(r[k]) for k in ('mixed_lo','mixed_hi','axial2_lo','axial2_hi','trace_error_hi')) for r in csv.DictReader(f)}
    a,b=read(2),read(4)
    C=witness_curvature()
    radius=C/F(24*64)
    rows=[]
    for v in (F(5,4),F(3,2)):
        values=[]
        for k in range(12*TIMESTEP+1,20*TIMESTEP,2):
            t=F(k,TIMESTEP)
            d=(4 if t<16 else 5)+(v==F(3,2))
            assert d*d<=v*v*t<(d+1)**2
            am,ah,az,av,_=a[t,d];bm,bh,bz,bv,_=b[t,d]
            values.append((const[0]-LOG2[1]*ah+gamma[0]*bm-av/2+LOG2[0]*bz,const[1]-LOG2[0]*am+gamma[1]*bh-az/2+LOG2[1]*bv))
        mid=tuple(sum(e[i] for e in values)/len(values) for i in (0,1))
        lo,hi=mid[0]-radius,mid[1]+radius
        assert hi<0
        frac=-hi/LOG2[1]
        r=(str(v),decimal_outward(mid[0]),decimal_outward(mid[1],True),decimal_outward(radius,True),decimal_outward(lo),decimal_outward(hi,True),decimal_outward(frac))
        print(*r,flush=True);rows.append(r)
    with (HERE/'ray_means.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('lambda','midpoint_lower','midpoint_upper','quadrature_radius_upper','mean_W_lower','mean_W_upper','negative_fraction_lower'));w.writerows(rows)
if __name__=='__main__':
    import sys
    if '--verify' in sys.argv:verify()
    else:run()
