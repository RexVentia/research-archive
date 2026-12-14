"""Sharpen existing 114-site radii, then enclose the ORIGINAL half-line nonlinear entropy.
Cumulative tensor residuals are unchanged. All dynamical error improvements are added only
over explicitly tracked segments. No extrapolation from finite sites.
"""
import csv, sys
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from order_cert import BASE, HERE, decimal, down, up
from windows import cf,err,sources,select,sqrtb,vol
from charge import moments
from split_sharp import sharp
from lie_coeff import bound

@cache
def degree(k):
    # Published rational upper bounds; exact independent reconstruction using lie_coeff.py.
    return {4:F(2464,1000),5:F(46,1000),6:F(520,1000),7:F(14,1000)}[k]
@cache
def edge_data(p):
    tab={}
    for name,n,rows,fn in sources(p,True):
        if n!=114:continue
        for t,row in rows.items():
            if not (50<=t<=141 and (4*t).denominator==1 and 'y0' in row and 'y1' in row):continue
            q=F(row['y0'])+F(row['y1'])+2*F(1,10**6)+2*err(p,name,t,True)
            if t not in tab or q<tab[t]:tab[t]=q
    return tab
@cache
def charge_cap(p,t):
    # t is any point of this quarter-time cell. || i[K,n0+n1] ||=1/2 exactly.
    pool=edge_data(p)
    choices=[F(2),F(3415,1000)*F(p,4)]
    for s in (t-F(1,2),t-F(1,4),t,t+F(1,4),t+F(1,2),t+F(3,4)):
        if s in pool:choices.append(pool[s]+max(abs(s-t),abs(s-t-F(1,4)))/2)
    q=min(choices)
    # A trajectory-independent choice of phase subtracts <Q> from the cubic coefficient.
    mean,second=moments(F(p,4))
    return up(sqrtb(second-mean**2)[1]+sqrtb(F(9,8)*q)[1])

@cache
def gain(p,steps,start,end):
    start,end=F(start),F(end)
    assert end>=start and (start*4).denominator==1
    if end==start:return F(0)
    step=F(1,steps);time=F(0);weighted=F(0);t=start
    # Partition into complete Trotter steps; a step straddling a quartile uses the worse cap.
    # All step counts used here are multiples of four (32,24,20).
    assert ((end-start)*steps).denominator==1
    if steps%4==0:
        while t<end:
            stop=min(end,t+F(1,4))
            weighted+=(stop-t)*charge_cap(p,t);t=stop
    else:
        while t<end:
            stop=t+step
            left=F((4*t).__floor__(),4);right=F((4*stop).__ceil__()-1,4)
            weighted+=step*max(charge_cap(p,left),charge_cap(p,right))
            t=stop
    time=end-start
    # Only the spatially connected tail at degree 8 or higher is borrowed unchanged.
    tail=F(253,100)*114*(4*step)**8/(9*(1-4*step))
    new=weighted*step**2/24+time*(step**3/16+sum(degree(k)*step**k/(k+1) for k in range(4,8))+tail)
    return max(F(0),down(sharp(114,steps,time,F(p,4))-new))
def segment_gain(p,branch,t):
    parent=gain(p,32,F(50),F(100))
    if branch=='new':return parent+gain(p,24,F(100),t)
    if branch=='fast110':return parent+gain(p,24,F(100),F(110))+gain(p,20,F(110),t)
    if branch=='ext130':return parent+gain(p,24,F(100),F(110))+gain(p,20,F(110),F(130))+gain(p,24,F(130),t)
    if branch=='dense120':return parent+gain(p,24,F(100),F(120))+gain(p,24,F(120),t)
    if branch=='fine130':return parent+gain(p,24,F(100),F(130))+gain(p,24,F(130),t)
    if branch=='mid':return gain(p,32,F(50),t)
    if branch=='back135':return parent+gain(p,24,F(100),F(135))  # no credit on backward steps
    if branch in ('fast120','120bridge','132bridge'):
        # Check recorded bridge which carried the direct 100 -> 120 trajectory.
        with (BASE/'results'/f'bridge_120_{p}.csv').open() as f:row=next(csv.DictReader(f))
        assert int(row['source_start'])==100 and F(row['transferred_radius'])<cf.center_start(120,p)
        sg=parent+gain(p,24,F(100),F(120))
        if branch=='132bridge':return sg+gain(p,30,F(120),F(132))+gain(p,30,F(132),t)
        return sg+gain(p,20 if branch=='fast120' else 30,F(120),t)
    if branch in ('75','88'):
        sg=gain(p,32,F(50),F(75))
        if branch=='88':return sg+gain(p,30,F(75),F(88))+gain(p,30,F(88),t)
        return sg+gain(p,30,F(75),t)
    return F(0)
@cache
def choose(p,t,d):
    opts=[]
    for name,n,rows,fn in sources(p,True):
        if n!=114 or t not in rows or 'u'+str(d) not in rows[t]:continue
        sg=segment_gain(p,name,t)
        original=err(p,name,t,True)
        opts.append((original-sg,name,rows[t],sg))
    return min(opts,key=lambda x:x[0])
def proof(t,d,half,pieces):
    caps=[];pads=[];meta=[]
    for p in (2,1):
        rad,name,row,saving=choose(p,t,d)
        rad+=half*sqrtb(F(p,4)*(1-F(p,4)))[1]
        cf.core.fine.radius=lambda _r,_n,_s:rad
        caps.append(cf.core.fine.asym(row,114,1,d,pieces=pieces))
        # volume increases with time; use the exact node when half=0.
        end=F(((t+half)*32).__ceil__(),32)
        v=cf.volume(114,d,end,p)
        if end>=134:v=min(v,cf.volume(114,d,end,p,b=8))
        pads.append(cf.entropy_padding(row,p,d,rad,v))
        meta.extend([name,decimal(up(rad)),decimal(down(saving))])
    lo=caps[0][0]-caps[1][1]-sum(pads);hi=caps[0][1]-caps[1][0]+sum(pads)
    return [str(t),d,str(half),decimal(down(lo)),decimal(up(hi)),*meta]
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--times',default='134,135');parser.add_argument('--sites',default='26,27,28')
    parser.add_argument('--pieces',type=int,default=160);parser.add_argument('--half',type=F,default=F(0))
    parser.add_argument('--output',default=str(HERE/'retimed_nodes.csv'))
    args=parser.parse_args()
    with Path(args.output).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['theta','d','half','G_lower','G_upper','A_source','A_radius','A_saving','B_source','B_radius','B_saving'])
        for t in map(F,args.times.split(',')):
            for d in map(int,args.sites.split(',')):
                r=proof(t,d,args.half,args.pieces);w.writerow(r);f.flush();print(r,flush=True)
