"""Reuse the two stored trajectories. No extrapolation or time interpolation."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import gammaincc
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'第七轮'/'分布'))
from common import D,tags,read,raw,h,C,save,runs
def data(rank):
    a={(int(r['t']),int(r['d'])):np.array([float(r[c]) for c in ('X','Y','Z','XX')])
       for r in read(D/(tags[rank]+'_p2.csv'))}
    b=raw(rank,1)
    assert a.keys()==b.keys()
    vals={}
    for k in a:
        x,y,z,T=a[k]; X,Y,Z,_=b[k]
        gap=C(b[k][:3])-C(a[k][:3])
        approx=C(b[k][:3])-np.log(2)+h(x)
        W=X*X+Y*Y-x*x-y*y-z*z
        one=1.6*X-.64-T
        two=1.6*X-.8*Y-.8-T
        assert approx>=gap-1e-9
        vals[k]=np.array([x,abs(y),abs(z),T,X,Y,gap,approx,W,one,two,x*x-T])
    return vals
def survival(s,k):
    if k==0:return (2.7*np.exp(-2.3*s)-2.3*np.exp(-2.7*s))/.4
    return gammaincc(k,k*s)
cols='XA absYA absZA XXA XB YB gap dropYZ W Xonly XY excess'
bands=[];freq=[]
for rank in tags:
    vals=data(rank);end=max(t for t,d in vals)
    for lo,hi in [(75,200),(225,400),(425,750)]:
        if hi>end:continue
        for a,b in [(.6,.95),(.95,1.25),(1.25,1.6),(1.6,1.9),(1.9,2.25)]:
            # Each recorded time gets the same weight.
            groups=[np.array([vals[t,d] for d in range(int(b*t**.5)+1)
                              if a<=(d+.5)/np.sqrt(t)<b]) for t in range(lo,hi+1,5)]
            assert all(len(g) for g in groups)
            av=np.mean([g.mean(0) for g in groups],axis=0)
            bands.append([rank,lo,hi,a,b,sum(map(len,groups)),*av,
                          min(g[:,9].mean() for g in groups),min(g[:,6].mean() for g in groups)])
    floor=np.array([-np.log(2),-1,-3.24,-1.8-np.sqrt(3.2)])
    for step in (5,10):
        ts=np.arange(step,end+1,step)
        for R in range(6,33):
            rawv=np.array([[vals.get((t,d),np.full(12,np.nan)) for d in range(R,2*R)] for t in ts])
            have=np.isfinite(rawv[:,:,0]).mean(axis=1)
            mean=np.nan_to_num(rawv).mean(axis=1)
            for k in (0,4,8):
                w=survival((ts-step/2)/R**2,k)-survival((ts+step/2)/R**2,k)
                miss=1-w@have
                assert miss>=-1e-12 and np.min(w)>=-1e-13
                low=w@mean[:,[6,8,9,10]]+miss*floor
                freq.append([rank,step,k,R,miss,*low])
        for k in (0,4,8):
            print(rank,step,k,[runs(r[3] for r in freq if r[:3]==[rank,step,k] and r[i]>0) for i in range(5,9)])
save(here/'bands.csv','rank first last left right n '+cols+' min_Xonly min_gap',bands)
save(here/'kernels.csv','rank step shape R missing gap W Xonly XY',freq)
