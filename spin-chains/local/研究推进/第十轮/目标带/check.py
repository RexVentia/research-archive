"""Recompute a current witness directly from archived A trajectories."""
from pathlib import Path
from math import sqrt, log, pi
import csv
here=Path(__file__).resolve().parent
out=[]
windows=[]
for rank,filename in [(16,'N641_D16_s2_p2.csv'),(24,'N451_D24_s3_p2.csv')]:
    bands={}
    traces={}
    with (here.parents[1]/'第七轮'/'分布'/filename).open(encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            t,j=int(row['t']),int(row['d'])
            if t>=75:
                traces.setdefault(j,{})[t]=(1-sum(float(row[key]) for key in ['XX','YY','ZZ']))/4
            if t>=75 and 37**2*t <= (20*j+10)**2 <= 41**2*t:
                bands.setdefault(t,[]).append({k:float(row[k]) for k in ['XX','YY','ZZ','YZ','ZY']})
    for t,rows in sorted(bands.items()):
        n=len(rows)
        R=sqrt(t)
        E=sum((1-r['XX']-r['YY']-r['ZZ'])/4 for r in rows)
        F=sum(r['YZ']-r['ZY'] for r in rows)
        xx=sum(r['XX'] for r in rows)/n
        witness=F**2/(8*n*E)+2*E/n
        assert E>0 and witness<=1-xx+1e-8
        out.append([rank,t,n,xx,E,F,R*E/log(R),witness])
        if t in [100,400,750]:print(out[-1])
    assert len(bands)==(136 if rank==16 else 66)
    for j,ts in sorted(traces.items()):
        k=j+.5
        lo,hi=(k/2.05)**2,(k/1.85)**2
        start,end=5*int(lo//5),5*(int(hi//5)+1)
        if not all(t in ts for t in range(start,end+1,5)):continue
        total=0
        for t in range(start,end,5):
            l,u=max(t,lo),min(t+5,hi)
            total+=(u-l)*(ts[t]+(ts[t+5]-ts[t])*((l+u)/2-t)/5)
        windows.append([rank,j,lo,hi,total,total/log(k)])
    selected=[r for r in windows if r[0]==rank]
    print('windows',rank,len(selected),selected[0],selected[-1],max(r[-1] for r in selected))
with (here/'windows.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('rank j start end B_approx B_over_log_k'.split())
    w.writerows(windows)
with (here/'band.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('rank t n XX E F scaled_energy deficit_lower'.split())
    w.writerows(out)
c=2/(3*pi*sqrt(2*pi))
print('c, energy threshold, log coefficient',c,.2*c*c/(2*.003996),.2**2*c*c)
a=1/sqrt(8)
c1=4/pi*(a*(pi/8-.25)+1/(16*pi*a))
threshold=.2*c1*c1/(2*.003996)
from math import exp
assert .13588205<c1<.13588206 and .46206036<threshold<.46206037
assert 2*threshold/2.05>.45079 and 2*threshold/2.05*exp(-2/1.85**2)>.25129
print('vertical, improved threshold',c1,threshold)
print('min witness, max scaled E',min(r[-1] for r in out),max(r[-2] for r in out))
