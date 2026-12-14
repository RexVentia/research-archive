"""Matched B level, direct count of improvements and exact rational log bounds."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys
import numpy as np
sys.dont_write_bytecode=True
from cluster import HERE,save,q


def lnb(x):
    # log x, 1 <= x <= 2. Enclose the positive tail by a geometric sum.
    r=(x-1)/(x+1)
    s=sum(2*r**k/k for k in range(1,41,2))
    return s,s+2*r**41/(41*(1-r*r))


def check():
    L,U=lnb(F(2))
    l,u=lnb(F(256,255))
    lo,hi=8*L-u,8*U-l
    r=F(127,128)
    hhi=8*U-F(255,256)*lo
    slope=2*r/hi
    offset=1-r*r-hhi*4*r/lo
    assert slope>F(35,100) and offset>-F(3,1000)
    print('rigorous lower bounds, displayed in decimal',float(slope),float(offset))


def pair(rows,target):
    # First downward crossing, then first upward crossing. Interpolate the
    # raw longitudinal coordinate and the two mixing terms on that edge.
    got={}
    for left,right in zip(rows,rows[1:]):
        b0,b1=left['zB'],right['zB']
        if not got and b0>target>=b1:side='in'
        elif 'in' in got and b0<target<=b1:side='out'
        else:continue
        t=(target-b0)/(b1-b0)
        v={k:left[k]+t*(right[k]-left[k]) for k in ['x','zA','MA','MB']}
        v['YB']=1-v['MB']-target**2
        v['W']=v['MA']+v['YB']-1
        got[side]=v
        if side=='out':break
    if 'out' not in got:return {}
    return {prefix+'_'+k:v for prefix,d in list(got.items())+[
        ('diff',{k:got['in'][k]-got['out'][k] for k in got['in']})] for k,v in d.items()}


if __name__=='__main__':
    check()
    data={}
    extra=[]
    with (HERE/'sites.csv').open() as fp:
        for row in csv.DictReader(fp):
            key=tuple(row[k] for k in ['split','run','t'])
            r={k:float(v) for k,v in row.items() if k not in ['split','run','t']}
            data.setdefault(key,[]).append(r)
            D=r['W']+q(r['zA2'])
            assert D<=1+1e-13
            if D>0:assert r['G']<=-D/2+1e-12
            if D>0>=r['W']:extra.append(dict(**row,D=D))
    save('extra.csv',extra)
    out=[]
    for z in [.35,.4,.45,.5]:
        for (s,r,t),rows in data.items():
            out.append(dict(split=s,run=r,t=t,zB=z,**pair(rows,z)))
    save('paired.csv',out)
    for z in [.35,.4,.45,.5]:
        for s in ['train','late','new','extend']:
            m=[v for v in out if v['split']==s and v['zB']==z and 'in_W' in v]
            if not m:continue
            print(z,s,len(m),*[round(np.mean([v[k] for v in m]),4) for k in
                      ['in_x','out_x','in_MA','out_MA','in_YB','out_YB','diff_W']],
                  round(min(v['diff_W'] for v in m),4))
