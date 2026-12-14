"""Matched partial sums. Never impute an unobserved outer tail."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'第七轮'/'分布'))
from common import raw,h,C,save
z=brentq(lambda x:h(x)+h(.5)-np.log(2),0,.999999)
rows=[]
for rank in (16,24):
    a,b=raw(rank,2),raw(rank,1)
    assert a.keys()==b.keys()
    for t in sorted({t for t,j in a}):
        R=t**.5
        for width in (2.,2.8):
            n=int(np.floor(width*R+.5))
            A,B=[np.array([g[t,j][:3] for j in range(n)]) for g in (a,b)]
            x=A[:,0];da=(1-x)/2;db=(1-(np.sqrt(.75)*B[:,0]+.5*B[:,2]))/2
            imp=1-(A*A).sum(1)
            assert min(da.min(),db.min(),imp.min())>=-1e-8
            dx=da.sum()
            positive=np.maximum(C(B)-C(A),0)
            proxy=np.maximum(h(.5)-np.log(2)+h(x),0)
            mid=(abs(x)<=.90)
            small=(abs(x)<=.75)
            rows.append([rank,t,width,n,dx/R,db.sum()/R,imp.sum()/R,
                da[mid].sum()/dx,da[small].sum()/dx,mid.sum()/R,(abs(x)<=z).sum()/R,
                np.sum(mid & (positive>.01))/max(1,mid.sum()),positive.sum()/dx,
                proxy.sum()/dx,np.abs(positive-proxy).sum()/dx,da@np.abs(C(B)-h(.5))/dx,
                np.sum(positive>.01)/R,positive.sum()/R])
save(here/'matched.csv','rank t width n DA_R DB_R impurity_R weight90 weight75 count90_R countStar_R hit90 actual_DA proxy_DA absError_DA Bshift countGap_R actual_R',rows)
print('x*',z)
for r in rows:
    if r[1] in (100,200,300,400,550,750) and r[2]==2.8:print(' '.join('%.4f'%v for v in r))
