"""Verify norms exactly. Evaluate leading entropy terms, not finite-R certificates."""
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'第六轮/多端场'))
sys.path.insert(0,str(D.parent/'分布'))
from gram import K
from common import D as DD,read,weights,raw,save,runs,h,C
from fractions import Fraction as F
import numpy as np,math
p=F(1,2)
choices=[([-1],[1],F(11,2)),([1,-2],[0,1],F(17,2)),([4,-9,4],[0,2,-1],F(313,30))]
def norm(c,d):
    return sum(c[i]*c[j]*K(i+1,j+1,p)+4*d[i]*d[j]*K(i,j,p,F(3,2)) for i in range(len(c)) for j in range(len(c)))
assert norm([1],[1])-4==F(3,2)
slopes=np.zeros((3,3))
for i,(c,d,N2) in enumerate(choices):
    assert sum(c)+sum(d)==0 and norm(c,d)==N2
    slopes[i,:i+1]=(np.array(c)-d)/math.sqrt(N2)
ref=np.array([.88,-.34,.23]);g=ref*np.arctanh(np.linalg.norm(ref))/np.linalg.norm(ref);g[2]-=np.arctanh(ref[2])
s=.38;y=math.sqrt(1-s*s);a=s*np.arctanh(y)/y;k=C(ref)-ref@g-math.log(2)+h(y)-s*a
cost=abs(k)+np.linalg.norm(g)+a*np.abs(slopes).sum(1)
assert .55-math.log(2)+h(y)>.01679
print('absolute bounds',cost)
def fields(tag):
    return [{(int(r['t']),int(r['d'])):float(r['Z']) for r in read(D/f'{tag}_k{n}.csv')} for n in (3,5,7)]
def compare(rank,tag,end):
    B=raw(rank,1);W=fields(tag)
    assert all(max(t for t,j in w)==end for w in W)
    def calc(t,ds):
        z=np.array([np.mean([w[t,j] for j in ds]) for w in W]);b=np.mean([B[t,j][:3] for j in ds],0)
        r=slopes@z
        return [*z,*r,*(b@g+k+a*r)]
    rows=[]
    for band,l,u in [('middle',1.45,1.70),('inner',1.2,1.6),('outer',1.6,1.85)]:
        for t in range(50,end+1,5):
            ds=list(range(math.ceil(l*math.sqrt(t)-.5),math.floor(u*math.sqrt(t)-.5)+1))
            rows.append([tag,t,band,ds[0],ds[-1],*calc(t,ds)])
        z=[r for r in rows if r[2]==band]
        print(tag,band,'last nonpositive',*[max([r[1] for r in z if r[i]<=0],default=None) for i in (-3,-2,-1)],'last',np.round(z[-1][-3:],5))
    windows=[]
    for d in range(12,43):
        ds=list(range(d,d+d//10+1));tc=5*round(((np.mean(ds)+.5)/1.57)**2/5)
        if tc>end:continue
        ts=[t for t in range(5,end+1,5) if (t,ds[-1]) in B]
        x=np.array([calc(t,ds)[-3:] for t in ts])
        for f in (40,80,160,320):
            w=weights(ts,tc,d,f);miss=max(0.,1-sum(w))
            assert max(abs(w-weights(ts,tc,d,f,64)))<2e-12 and sum(w)<=1+1e-10
            windows.append([tag,d,ds[-1],tc,f,miss,*(w@x-miss*cost)])
    for f in (40,80,160,320):print(tag,f,[runs(r[1] for r in windows if r[4]==f and r[i]>0) for i in (-3,-2,-1)])
    return rows,windows
if __name__=='__main__':
    x,y=compare(16,'N641_D16_s2',750);u,v=compare(24,'N331_D20_s3',250)
    save(D/'bands.csv','tag t band first last z1 z2 z3 s1 s2 s3 J1 J2 J3',x+u)
    save(D/'windows.csv','tag first last center kappa missing J1 J2 J3',y+v)
    z={(r[1],r[2]):np.array(r[-3:]) for r in x}
    print('max abs middle drift from 100',np.max([abs(z[r[1],r[2]]-r[-3:]) for r in u if r[2]=='middle' and r[1]>=100],axis=0))
