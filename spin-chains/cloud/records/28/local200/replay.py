"""Conservative, integer, operator-cone and segment bounds for the traced sweep."""
import math, sys, csv
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
import numpy as np

ROOT=Path(__file__).resolve().parent
STEPS=400
CONE=10**16
WEIGHT=10**24
RATIO=F(1011,990)**2
ROUND=F(3,10**8)
PERT=(ROUND*WEIGHT).__ceil__()
cuts=[0,1,10**4,10**7,10**9,10**11,10**12,10**13,10**14,10**15,3*10**15,CONE]
def ceiling(a,b):return (a+b-1)//b
def root(a):
    q=math.isqrt(max(0,a)*WEIGHT);return q+1
def load(tag):
    path=ROOT/(tag+'_verified.bin')
    if not path.exists():path=ROOT/(tag+'.bin')
    rec=np.fromfile(path,np.dtype([('step','<i4'),('j','<i4'),('e','<f8')]))
    assert rec[-1]['step']==STEPS
    sw={}
    for (step,j,e) in rec.tolist():
        sign=j>=0
        bond=j if sign else -1-j
        num,den=float(e).as_integer_ratio()
        ew=ceiling(num*WEIGHT*RATIO.numerator*10000000001,den*RATIO.denominator*10000000000)
        sw.setdefault((step,sign),[]).append((bond,ew))
    return sw
def analyze(sw,d):
    # The difference between [0,k+1] and [0,k] on the right, or the mirrored left difference.
    # Stored doubled operator norms for a single-site projection centered by I/2.
    right=[0]*290;left=[0]*290;out=defaultdict(lambda:[0,0,0,0,0]);stops=[0,100,150,175,190,195,198,199,199.5]
    for step in range(STEPS,0,-1):
        for forw in [False,True]:
            gs=sw[step,forw]
            raw=sorted(gs);n=len(raw)
            assert raw[0][0]==0 and raw[-1][0]==n-1
            for j,_ in reversed(gs):
                if j>=d:
                    op=right[j-1] if j>d else CONE
                    right[j]=min(2*CONE,right[j]+ceiling(op,4))
                else:
                    op=left[j+1] if j+1<d else CONE
                    left[j]=min(2*CONE,left[j]+ceiling(op,4))
            # Coefficients for crossing any specified cut over all future gates;
            # adding the entire present sweep conservatively dominates its remainder.
            lam=[0]*n;tot=0
            for j in range(n-1,d-1,-1):
                tot=min(CONE,tot+right[j]);lam[j]=tot
            tot=0
            for j in range(min(d,n)):
                tot=min(CONE,tot+left[j]);lam[j]=tot
            accum=[0];single=[0];plain=local=0
            for ((j,ew),b) in zip(raw,lam):
                accum.append(accum[-1]+ew)
                a=root(ew) if ew else 0
                plain+=a;local+=min(a,ew+ceiling(a*b,CONE));single.append(local)
            sq=root(accum[-1]);boundaries={0,n,d}
            import bisect
            lpart=lam[:d];rpart=list(reversed(lam[d:]))
            for th in cuts:
                boundaries.add(bisect.bisect_right(lpart,th))
                boundaries.add(n-bisect.bisect_right(rpart,th))
            ends=sorted(boundaries);dp=[0]
            for pos,stop in enumerate(ends[1:]):
                candidates=[]
                for off,start in enumerate(ends[:pos+1]):
                    ew=accum[stop]-accum[start];rw=root(ew)
                    b=lam[stop-1] if stop<=d else lam[start] if start>=d else CONE
                    candidates.append(dp[off]+min(rw,ew+ceiling(rw*b,CONE),single[stop]-single[start]))
                dp.append(min(candidates))
            best=dp[-1]
            for t in stops:
                if step/2>t:
                    o=out[t]
                    for ix,c in enumerate((plain,local,sq,best,n*PERT)):o[ix]+=c
    return out
def main():
    with (ROOT/'costs.csv').open('w',newline='') as fp:
        w=csv.writer(fp);w.writerow(['p','d','start','gate_L1','gate_local','global_sweeps','local_segments','rounding','certified_local_segments'])
        for tag in ['A','B']:
            sw=load(tag)
            for d in range(14,28):
                out=analyze(sw,d)
                for t,costs in sorted(out.items()):
                    vals=costs+[costs[-2]+costs[-1]]
                    # export with an explicit outward rounding to the printed grid
                    w.writerow([tag,d,t,*[format(ceiling(x*10**9,WEIGHT)/1e9,'.9f') for x in vals]])
                if d in (14,20,27):
                    print(tag,d,{t:round((cs[3]+cs[4])/WEIGHT,6) for t,cs in sorted(out.items())},flush=True)
if __name__=='__main__':main()
