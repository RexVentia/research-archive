"""One-dimensional outward certificates for the exact qubit entropy gap.
Run: OPENBLAS_NUM_THREADS=1 python cert.py PATH/next-certs.
Floating optimizers propose thresholds and points only. All acceptance checks
below use integer arithmetic and enclosing rational log series from decide.py.
"""
import csv, sys, math, functools
from fractions import Fraction
from pathlib import Path
from pilot import read_rows, endpoints
from scipy.optimize import brentq
ROOT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path('next-certs').resolve()
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'shortpaper-d15'))
from decide import entropy as entropy0,D as SD
S=2**44
MILL=10**6

def down(a,b):return a//b
def up(a,b):return -(-a//b)
def flo(x):return (x*S).__floor__()
def cei(x):return (x*S).__ceil__()
def rtlo(x):return math.isqrt(max(x,0))
def rthi(x):return rtlo(x)+1
def ortlo(x):return rtlo(S*S-x*x)
def orthi(x):return min(S,rthi(S*S-x*x))

@functools.lru_cache(maxsize=120000)
def h_node(z):
    q=(S-z)*SD
    lo=entropy0(q//(2*S))[0]; hi=entropy0(up(q,2*S))[1]
    return flo(lo),cei(hi)
def h(z):
    z=max(0,min(S,z))
    d=S-z
    step=1<<max(0,d.bit_length()-1-11)
    l=z//step*step
    if l==z:return h_node(z)
    r=l+step
    ll,lh=h_node(l);rl,rh=h_node(r)
    # h((1-z)/2) is concave with |h''|=1/(1-z^2).
    return down((r-z)*ll+(z-l)*rl,step),up((r-z)*lh+(z-l)*rh,step)+up(S*step**2,8*(S*S-r*r))

def box(cent):
    y,lam=map(Fraction,cent); pad=Fraction(1,10**11)
    z=abs(1-2*y);r=1-2*lam
    zl=max(0,flo(z-2*pad));zh=min(S,cei(z+2*pad))
    rl=max(0,flo(r-2*pad));rh=min(S,cei(r+2*pad))
    return zl,zh,rtlo(rl*rl-zh*zh),min(S,rthi(rh*rh-zl*zl)),ortlo(rh),orthi(rl)
def extrema_cell(mode,center,e,l,r,maximize):
    zl,zh,bl,bh,sl,sh=center
    if mode=='T':
        dist=max(0,l-zh,zl-r)
        remain=4*e*e-dist*dist
        if remain<0:return None
        wid=rthi(remain)
        bhere=min(S,bh+wid) if maximize else max(0,bl-wid)
        if maximize:
            rad=min(S,rthi(r*r+bhere*bhere))
            return h(l)[1]-h(rad)[0]
        rad=rtlo(l*l+bhere*bhere)
        if rad>S:return None
        return h(r)[0]-h(rad)[1]
    # For fixed a=|r_z|, the transverse/mixedness pair is a circular arc.
    ul,uh=ortlo(r),orthi(l);u0l,u0h=ortlo(zh),orthi(zl)
    numerator=S*S-2*e*e-r*zh
    if numerator>uh*u0h:return None
    if numerator<=0 or u0l==0:
        co=0;si=S;no_control=True
    else:
        co=down(S*numerator,uh*u0h);si=orthi(co);no_control=False
    if maximize:
        shere=0 if no_control else max(0,down(ul*(sl*co-bh*si),S*u0h))
        return h(l)[1]-h(orthi(shere))[0]
    if no_control or co*u0l<=sh*S:shere=uh
    else:shere=min(uh,up(uh*(sh*co+bh*si),S*u0l))
    return h(r)[0]-h(ortlo(shere))[1]

def passes(mode,center,e_micro,H,maximize):
    e=up(e_micro*S,MILL);zl,zh=center[:2]
    todo=[(max(0,zl-2*e),min(S,zh+2*e))]
    cnt=0
    while todo:
        l,r=todo.pop();cnt+=1
        v=extrema_cell(mode,center,e,l,r,maximize)
        if v is None or (v<H if maximize else v>H):continue
        m=(l+r)//2
        if m==l or cnt>500000:return False,cnt
        todo.extend(((l,m),(m,r)))
    return True,cnt
def entropy_point(z,b):
    r2=z*z+b*b;assert r2<=S*S
    return h(z)[0]-h(rtlo(r2))[1],h(z)[1]-h(min(S,rthi(r2)))[0]
def pt_feasible(mode,center,e_micro,pt):
    zl,zh,bl,bh,sl,sh=center
    z,b=pt
    if z*z+b*b>S*S:return False
    if mode=='T':
        return (max(abs(z-zl),abs(z-zh))**2+max(abs(b-bl),abs(b-bh))**2)*MILL**2 <=4*e_micro**2*S**2
    s=rtlo(S*S-z*z-b*b)
    return (S*S-z*zl-b*bl-s*sl)*MILL**2<=2*e_micro**2*S*S
def fitpoint(pt):
    z,b=pt
    f=min(1-2e-10,(1-2e-10)/max(1e-20,math.hypot(z,b)))
    return int(z*f*S),int(b*f*S)
def gap(a,b,mode,ea,eb):
    return endpoints(a,ea,mode,True)[0]-endpoints(b,eb,mode,False)[0]
def lower(a,b,mode,ea,eb):
    ca,cb=box(a),box(b)
    A=endpoints(a,ea/MILL,mode,True)[0];B=endpoints(b,eb/MILL,mode,False)[0]
    level=int(.5*(A+B)*S)
    w1,n=passes(mode,ca,ea,level,True)
    w2,m=passes(mode,cb,eb,level,False)
    return w1 and w2, n+m,level
def opposite(a,b,mode,ea,eb,dynamic_a,dynamic_b):
    # A zero radius center would require retaining its exact unknown phase. Test
    # that branch directly by its entropy bounds from y and lambda.
    pts=[]
    vals=[]
    for center,radius,fit,high in [(a,ea,dynamic_a,True),(b,eb,dynamic_b,False)]:
        if radius==0:
            zlo,zhi,_,_,slo,shi=box(center)
            vals.append((h(zhi)[0]-h(ortlo(shi))[1],h(zlo)[1]-h(orthi(slo))[0]))
            pts.append(('center','center'))
        else:
            vv,proposed=endpoints(center,fit,mode,high)
            pt=fitpoint(proposed)
            if not pt_feasible(mode,box(center),radius,pt):
                return False,[],None
            pts.append(pt);vals.append(entropy_point(*pt))
    return vals[0][0]>vals[1][1],pts,vals[0][0]-vals[1][1]
def sharp(rows,mode,ea_fixed=None):
    numerical=[]
    for name,d,a,b in rows:
        if ea_fixed is None:
            e=brentq(lambda x:gap(a,b,mode,x,x),0,.2)
        else:
            if gap(a,b,mode,ea_fixed/MILL,0)>=0: e=-1
            else:e=brentq(lambda x:gap(a,b,mode,ea_fixed/MILL,x),0,.5)
        numerical.append((e,name,d,a,b))
    return numerical
def verify_group(numerical,mode,ea_fixed=None,granularity=10,logs=None):
    numerical=sorted(numerical)
    root,name,site,ca,cb=numerical[0]
    assert root>0
    e_lo=max(0,int(root*MILL)//granularity*granularity-granularity)
    e_hi=e_lo+3*granularity
    n=0
    for _,nm,d,a,b in numerical:
        ea=e_lo if ea_fixed is None else ea_fixed
        ok,cnt,level=lower(a,b,mode,ea,e_lo)
        assert ok,(mode,nm,d,e_lo,cnt)
        if logs is not None:logs.append((mode,ea,e_lo,nm,d,level,cnt))
        n+=cnt
    upper_a=e_hi if ea_fixed is None else ea_fixed
    test_a=(root+granularity/(4*MILL)) if ea_fixed is None else max(0,(ea_fixed-0.02)/MILL)
    valid,point,margin=opposite(ca,cb,mode,upper_a,e_hi,test_a,root+granularity/(4*MILL))
    assert valid,(mode,name,site,e_hi,ea_fixed,point,margin)
    return [mode,'equal' if ea_fixed is None else ea_fixed,e_lo,e_hi,name,site,point[0][0],point[0][1],point[1][0],point[1][1],margin,n]

if __name__=='__main__':
    rows=read_rows(ROOT)
    print('centers',len(rows),flush=True)
    logs=[];results=[]
    hdr=['metric','fixed_A_millionths','cert_B_lower_millionths','opposite_B_upper_millionths','obstruction_series','d','zA_num','bA_num','zB_num','bB_num','opposite_gap_lower_num','cell_visits']
    for mode in ('T','P'):
        numeric=sharp(rows,mode)
        for name in sorted({r[1] for r in numeric}):
            subset=[r for r in numeric if r[1]==name]
            result=verify_group(subset,mode,logs=logs);results.append(result);print(result[:6],flush=True)
        for ea in ([0,20000,40000,60000] if mode=='T' else [0,40000,80000,100000,120000]):
            numeric=sharp(rows,mode,ea)
            result=verify_group(numeric,mode,ea,logs=logs);results.append(result);print(result[:6],flush=True)
        with (OUT/'thresholds.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(hdr);w.writerows(results)
        with (OUT/'certificate_levels.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['metric','radius_A_millionths','radius_B_millionths','series','site','separator_num','cell_visits']);w.writerows(logs)
