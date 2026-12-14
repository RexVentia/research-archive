"""Directly certify equal-time spatial means of two-point spin covariances."""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
import sys
import csv
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'challenge-ray'))
import split_kernel as c

def enclose(x,e,lo,hi):return max(F(lo),x-e),min(F(hi),x+e)
def avg(rows):return tuple(sum(x[i] for x in rows)/len(rows) for i in (0,1))
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def moments(state,items,p,sites,error):
    ids=[m for m,_ in items]
    ix={m:i for i,m in enumerate(ids)}
    w=4*p*(1-p); kmax=max(m.bit_count() for m in ids)
    wt=[w.numerator**k * w.denominator**(kmax-k) for k in range(kmax+1)]
    re,im=state[0].tolist(),state[1].tolist()
    mass=[wt[m.bit_count()]*(x*x+y*y) for m,x,y in zip(ids,re,im)]
    total=sum(mass);assert total>0
    obs={}
    for d in sorted({j+k for j in sites for k in (0,1,2,4,6)}):
        b=c.bit(d)
        occ=x=y=0
        for i,m in enumerate(ids):
            if m&b:
                l=ix[m^b]; W=wt[m.bit_count()-1]
                occ+=mass[i];x+=W*(re[l]*re[i]+im[l]*im[i]);y+=W*(re[l]*im[i]-im[l]*re[i])
        occ,X,Y=F(occ,total),F(x,total),F(y,total)
        z=p*(1-occ)+(1-p)*occ+w*X
        zz=1-2*occ
        r2=zz**2+4*w*(X*X+Y*Y)
        rl,rh=c.sqrt_bounds(r2)
        ls=max(F(0),(1-rh)/2-error),min(F(1,2),(1-rl)/2+error)
        sd=c.increasing_entropy(*enclose(min(z,1-z),error,0,F(1,2)))
        sr=c.increasing_entropy(*ls)
        obs[d]=(zz,X,Y,sub(sd,sr),sd,(4*ls[0]*(1-ls[0]),4*ls[1]*(1-ls[1])))
    res={'asymmetry':avg([obs[d][3] for d in sites]),'diagonal_entropy':avg([obs[d][4] for d in sites]),'mixedness':avg([obs[d][5] for d in sites])}
    for k in (1,2,4,6):
        intervals=[]
        for d in sites:
            a,b=c.bit(d),c.bit(d+k);ab=a^b
            overlap=0
            for i,m in enumerate(ids):
                if not bool(m&a)^bool(m&b):overlap+=mass[i];continue
                l=ix.get(m^ab)
                if l is not None:
                    overlap+=wt[m.bit_count()]*(re[i]*re[l]+im[i]*im[l])
            swap=F(overlap,total)
            zz,X,Y=obs[d][:3]
            z1,x1,y1=obs[d+k][:3]
            corr=2*swap-1-zz*z1-4*w*(X*x1+Y*y1)
            intervals.append(enclose(corr,8*error,-4,2))
        res[f'connected_k{k}']=avg(intervals)
    return res
def run(p,cut=60):
    items=c.configurations(cut+1,True)
    inside,ex,maxr,shell=c.graph(items,p,cut,True)
    kept=items[:inside.shape[0]];n=len(kept)
    norm_h=2*max(x.bit_count() for x,_ in kept)+1
    v=np.zeros(n,dtype=np.int64),np.zeros(n,dtype=np.int64);v[0][0]=c.GRID
    err=F(0);out={}
    for step in range(1,82):
        v,inc=c.timestep(v,inside,ex,maxr,shell,norm_h);err+=inc
        if step in (64,81):
            out[step]=moments(v,kept,p,range(5,10),err)
            print(p,step,float(err),flush=True)
    return out
def main():
    a,b=run(F(1,2)),run(F(1,4))
    rows=[]
    for step in a:
        for label,calc in [('A',a),('B',b)]:
            for name,(lo,hi) in calc[step].items():rows.append((str(F(step,4)),label,name,c.decimal_outward(lo),c.decimal_outward(hi,True)))
        for name in ('asymmetry','diagonal_entropy','mixedness'):
            lo,hi=sub(a[step][name],b[step][name])
            rows.append((str(F(step,4)),'A-B',name,c.decimal_outward(lo),c.decimal_outward(hi,True)))
    with (here/'window_certificate.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(('time','state','observable','lower','upper'));writer.writerows(rows)
    for r in rows:print(*r)
if __name__=='__main__':main()
