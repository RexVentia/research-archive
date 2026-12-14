"""Halfline entropy verification, including the six-bond collar, for a selected branch."""
from pathlib import Path
import csv,sys
from fractions import Fraction as F
from functools import cache
from analyze import core,priorread,priorradius,folder,sharp,records
sys.path.insert(0,str(folder.parent/'new-tail'))
from collar import volume,entropy_padding
from start import verified_start,initial_saving
@cache
def center_start(first,p):
    if first==75:
        sys.path.insert(0,str(folder.parent/'new-prefix'/'regenerate'))
        from bridge import rad
        return rad(p,F(75))-initial_saving(p)
    if first==88:
        a,rad=branch(75,p)
        return rad(a[F(88)],F(88))
    if first==126:
        a,rad=branch(100,p)
        return rad(a[F(126)],F(126))
    if first==100:return verified_start(p)
    if first==120:return oldradius(priorread(p)[F(120)],F(120),p)
    if first==132:
        a,rad=branch(120,p)
        return rad(a[F(132)],F(132))
    raise ValueError(first)
def oldradius(row,t,p):
    return verified_start(p)+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+sharp(114,50,t-100,F(p,4))
def branch(first,p):
    if first=='28':
        with (folder.parent/'new25-precision'/f'run_{p}_114_28_{116 if p==2 else 94}.csv').open() as f:
            a={F(r['t']):r for r in csv.DictReader(f) if r.get('wall_s') and r.get('u28')}
        def r28(row,t):
            return verified_start(p)+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+sharp(114,28,t-100,F(p,4))
        return a,r28
    if first=='old':
        a=priorread(p)
        return a,lambda r,t:oldradius(r,t,p)
    first=int(first)
    rank=(118 if p==2 else 96) if first in (100,126,132) else (100 if p==2 else 84)
    if first==75:rank=76 if p==2 else 62
    if first==88:rank=84 if p==2 else 70
    a=records(folder/f'run_{first}_{p}_114_30_{rank}.csv')
    def radius(r,t):
        return center_start(first,p)+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+sharp(114,30,t-first,F(p,4))
    return a,radius
def calculate(a,b,t,d,half,pieces):
    finite=[];radius=[];vols=[];allow=[]
    for p,X in ((2,a),(1,b)):
        data,rad=X;row=data[t];e=rad(row,t)+half*core.bell_sites.c.sqrtb(F(p,4)*(1-F(p,4)))[1]
        core.fine.radius=lambda _r,_n,_s:e
        finite.append(core.fine.asym(row,114,30,d,pieces=pieces))
        # Monotonic telescope in physical time, round the cell end upward.
        end=F(((t+half)*32).__ceil__(),32)
        v=volume(114,d,end,p)
        if end>135:v=min(v,volume(114,d,end,p,b=8))
        vols.append(v);allow.append(entropy_padding(row,p,d,e,v));radius.append(e)
    lo=finite[0][0]-finite[1][1]-sum(allow);hi=finite[0][1]-finite[1][0]+sum(allow)
    return [str(t),d,str(half),core.outward(lo,False),core.outward(hi,True),*[core.outward(x,True,10**12) for x in (*radius,*vols,*allow)]]
if __name__=='__main__':
    A,B,lo,hi,step,sites,res,half,out=sys.argv[1:]
    a,b=branch(A,2),branch(B,1);lo,hi,step,half=map(F,(lo,hi,step,half))
    ts=sorted(t for t in a[0].keys()&b[0].keys() if lo<=t<=hi and ((t-lo)/step).denominator==1)
    with (folder/out).open('w') as f:
        w=csv.writer(f);w.writerow(('theta','d','halfwidth','G_lo','G_hi','A_radius','B_radius','A_volume','B_volume','A_padding','B_padding'))
        for t in ts:
            for d in map(int,sites.split(',')):w.writerow(calculate(a,b,t,d,half,int(res)))
            f.flush()
