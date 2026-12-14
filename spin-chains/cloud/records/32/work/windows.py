"""One-site half-line entropy bounds and time-average certificates on moving windows.
Set XXX_PRIOR to the directory with the earlier numerical evidence, colocated folders intact.
"""
from fractions import Fraction as F
from functools import cache
from math import isqrt
from pathlib import Path
import csv, os, sys
HERE=Path(__file__).resolve().parent
PRIOR=Path(os.environ.get('XXX_PRIOR', HERE.parent/'input'/'prior')).resolve()
sys.path.insert(0,str(PRIOR/'new25-run'))
import confirm as cf
import check as initial
from sprint_interval import M2,atanh_up
from bell_sites import mixed_coord
from decide import sqrtb,entropy,ceilD
sys.path.insert(0,str(PRIOR/'new-prefix'/'regenerate'))
import bridge as br
from propose import optimize
OUT=Path(os.environ.get('XXX_RESULTS',HERE.parent/'results'))
def load_csv(path):
    with path.open() as f: return {F(r['t']):r for r in csv.DictReader(f) if r.get('wall_s')}
@cache
def sources(p, include_new):
    n,s,rows=initial.source(p,False)
    # Split and residual give finite-volume error; volume is handled separately.
    ans=[('init',n,rows,lambda r,t:F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(102,86,t,F(p,4)))]
    sh=PRIOR/'next-certs'/'next-shell'
    early=load_csv(sh/f'run_{p}_72_144_36.csv')
    def xr(r,t):return F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(72,144,t,F(p,4))
    ans.append(('early',72,early,xr))
    rank=36
    legacy=load_csv(PRIOR/'next-certs'/'shortpaper-d15'/f'run_{p}_92_136_{rank}.csv')
    ans.append(('legacy',92,legacy,lambda r,t:F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(92,136,t,F(p,4))))
    from continue_witness import refined_start,errors
    def start_at(t):
        if t==50:return refined_start(p,True)-cf.initial_saving(p)
        return sum(errors(p,F(t),local=True)[1])+F(1,10**12)-cf.initial_saving(p)
    for begin,ncell,sweeps,ra,rb in ((50,92,32,38,34),(70,114,36,44,36),(80,114,36,52,44),(100,114,32,58,46)):
        rows=load_csv(PRIOR/'work24'/'tube'/f'run_{p}_{ncell}_{sweeps}_{ra if p==2 else rb}.csv')
        @cache
        def anchor(b=begin):return start_at(b)
        def radius(r,t,anchor=anchor,begin=begin,ncell=ncell,sweeps=sweeps):return anchor()+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(ncell,sweeps,t-begin,F(p,4))
        ans.append((f'tube{begin}',ncell,rows,radius))
    ans.append(('mid',114,br.data(p),lambda r,t:br.rad(p,t)-cf.initial_saving(p)))
    for key in (75,88,100,120,132,'28','old'):
        rs,rad=cf.branch(key,p);ans.append((str(key),114,rs,rad))
    if include_new:
        f=HERE/'refined'/f'run_100_{p}_114_24_{140 if p==2 else 108}.csv'
        if f.is_file():
            ans.append(('new',114,load_csv(f),lambda r,t:br.rad(p,F(100))-cf.initial_saving(p)+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(114,24,t-100,F(p,4))))
        dense_file=HERE/'refined'/f'dense_run_120_{p}_114_24_{118 if p==2 else 96}.csv'
        source=next((x for x in ans if x[0]=='new'),None)
        if dense_file.is_file() and source and F(120) in source[2]:
            e120=source[3](source[2][F(120)],F(120))
            ans.append(('dense120',114,load_csv(dense_file),lambda r,t:e120+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(114,24,t-120,F(p,4))))
        fp=HERE/'refined'/f'local_run_130_{p}_114_24_96.csv'
        if p==1 and fp.is_file() and source and F(130) in source[2]:
            e130b=source[3](source[2][F(130)],F(130))
            ans.append(('fine130',114,load_csv(fp),lambda r,t:e130b+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(114,24,t-130,F(p,4))))
        back=HERE/'refined'/f'back_run_135_{p}_114_20_100.csv'
        if p==1 and back.is_file() and source and F(135) in source[2]:
            e135=source[3](source[2][F(135)],F(135))
            ans.append(('back135',114,load_csv(back),lambda r,t:e135+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(114,20,135-t,F(p,4))))
        fbridge=OUT/f'bridge_120_{p}.csv'
        old120=cf.center_start(120,p)
        if fbridge.is_file():
            with fbridge.open() as stream: r120=min(old120,F(next(csv.DictReader(stream))['transferred_radius']))
            for key in (120,132):
                ar,aa=cf.branch(key,p)
                ans.append((str(key)+'bridge',114,ar,lambda r,t,aa=aa:aa(r,t)-old120+r120))
        else:r120=old120
        if p==2:
            for anchor_t,rank in ((110,118),(120,126)):
                f=HERE/'refined'/f'run_{anchor_t}_2_114_20_{rank}.csv'
                if not f.is_file():continue
                if anchor_t==110:
                    key=next((x for x in ans if x[0]=='new'),None)
                    if key is None or F(110) not in key[2]:continue
                    e0=key[3](key[2][F(110)],F(110))
                else:e0=r120
                ans.append((f'fast{anchor_t}',114,load_csv(f),lambda r,t,at=anchor_t,e0=e0:e0+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(114,20,t-at,F(1,2))))
            extfile=HERE/'refined'/'run_130_2_114_24_128.csv'
            anchor=next((z for z in ans if z[0]=='fast110'),None)
            if extfile.is_file() and anchor and F(130) in anchor[2]:
                e130=anchor[3](anchor[2][F(130)],F(130))
                ans.append(('ext130',114,load_csv(extfile),lambda r,t:e130+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+cf.sharp(114,24,t-130,F(1,2))))
    return ans
@cache
def err(p,name,t,inc):
    _,_,rs,fn=next(s for s in sources(p,inc) if s[0]==name)
    return fn(rs[t],t)
@cache
def select(p,t,d,inc):
    pool=[]
    for name,n,rs,fn in sources(p,inc):
        if t not in rs or f'u{d}' not in rs[t]: continue
        if n==102 and t>82:continue
        pool.append((err(p,name,t,inc),name,n,rs[t]))
    e,name,n,row=min(pool,key=lambda x:x[0]);return name,n,row,e
@cache
def vol(n,d,end,p):
    # Positive convolution is monotone in time. Grid integer upper endpoint for caching.
    if (n==72 and end<=52) or (n==92 and end<=72) or (n==102 and end<=76) or (n==114 and end<=85):
        return initial.tail(n,F(end),F(p,4))
    val=cf.volume(n,d,F(end),p)
    if end>134:val=min(val,cf.volume(n,d,F(end),p,b=8))
    return val
@cache
def single(p,t,d,pieces,inc):
    name,n,row,e=select(p,t,d,inc)
    cf.core.fine.radius=lambda r,n,s:e
    lo,hi=cf.core.fine.asym(row,n,1,d,pieces=pieces)
    v=vol(n,d,t.__ceil__(),p)
    # For n=102,t<=70, v bounds pure-state Euclidean distance, hence trace distance.
    pad=cf.entropy_padding(row,p,d,e,v)
    return lo-pad,hi+pad,name,n,e
@cache
def mass(p):return M2(F(p,4))
@cache
def lower_curvature(t,u,d,inc):
    h=u-t;caps={}
    for p in (1,2):
        bounds=[]
        for x in (t,u):
            _,n,row,e=select(p,x,d,inc)
            sigma=sqrtb(F(p,4)*(1-F(p,4)))[1]
            cm=mixed_coord(row,d,e+h*sigma/2)[0]
            bounds.append(min(F(1),sqrtb(1-cm*cm)[1]+2*vol(n,d,u.__ceil__(),p)))
        caps[p]=max(bounds)
    if max(caps.values())>=1 or min(caps.values())==0:return None
    a,b=caps[2],caps[1]
    fA,fB=atanh_up(a),atanh_up(b)
    K=mass(2)*fA+mass(1)*fB+F(3,4)*fB/b
    return K
def curvature(t,u,d,inc):
    h=u-t;K=lower_curvature(t,u,d,inc);lip=F(186603,100000)*h/4
    return lip if K is None else min(lip,K*h*h/12)
def center_window(d,law):
    center=isqrt(d**3) if law=='3/2' else d*d//5
    return F((24*center+24)//25),F(26*center//25)
def run(d,law,pieces,inc,limits=None):
    left,right=limits if limits is not None else center_window(d,law)
    common=set.intersection(*(set().union(*(set(t for t,r in z[2].items() if f'u{d}' in r and not (z[0]=='init' and t>82)) for z in sources(p,inc))) for p in (2,1)))
    ts=sorted(t for t in common if left<=t<=right and ((120 if inc else 20)*t).denominator==1)
    assert ts[0]==left and ts[-1]==right and max(u-t for t,u in zip(ts,ts[1:]))<=F(1,2),(d,law,left,right)
    nd=[]
    for t in ts:
        a=single(2,t,d,pieces,inc);b=single(1,t,d,pieces,inc)
        nd.append((t,a[1]-b[0],a[2],b[2]))
    area=F(0);base=F(0)
    for (t,gt,*_),(u,gu,*_) in zip(nd,nd[1:]):
        trap=(u-t)*(gt+gu)/2;base+=trap;area+=trap+(u-t)*curvature(t,u,d,inc)
    def up(v):return cf.core.outward(v,True,10**8)
    return [d,law,str(left),str(right),len(nd),up(base/(right-left)),up((area-base)/(right-left)),up(area/(right-left))]
if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('ids');ap.add_argument('tag');ap.add_argument('--laws',default='3/2,2');ap.add_argument('--pieces',type=int,default=24);ap.add_argument('--new',action='store_true');args=ap.parse_args()
    with (OUT/f'windows_{args.tag}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','power','left','right','nodes','trapezoid_upper','curvature_padding','halfline_average_upper'])
        for d in map(int,args.ids.split(',')):
            for law in args.laws.split(','):
                ans=run(d,law,args.pieces,args.new);w.writerow(ans);f.flush();print(ans,flush=True)
