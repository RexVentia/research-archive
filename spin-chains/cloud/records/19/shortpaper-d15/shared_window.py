"""Choose a continuous negative-sign window shared by the newly reached consecutive sites."""
from fractions import Fraction as F
from pathlib import Path
import csv
from decide import rows
from windows import get
from summarize import outward
n,s,r=92,136,36
a,b=(rows(p,n,s,r) for p in (2,1))
available=sorted(t for t in a.keys()&b.keys() if t>=52)
def interval(d,t,w):return get(n,s,r,d,t,w)
far=14
for d in range(15,23):
    if any(interval(d,t,F(0))[1]<0 for t in available): far=d
    else: break
scores=[]
for t in available:
    gaps=[interval(d,t,F(0))[1] for d in range(15,far+1)]
    scores.append((max(gaps),t))
score,t=min(scores)
if score>=0:raise ValueError('No common time for the complete consecutive block')
for width in map(F,('0.05','0.025','0.02','0.01','0.005','0.002','0.001','0.0005','0.0001')):
    gaps=[interval(d,t,width) for d in range(15,far+1)]
    if max(h for l,h in gaps)<0:break
else:raise ValueError('No strictly negative shared window at tried resolutions')
with Path(__file__).with_name('shared_window.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(('d','left','right','lower','upper'))
    for d,(l,h) in enumerate(gaps,15):wr.writerow((d,str(t-width),str(t+width),outward(l,False),outward(h,True)))
print('d15 through',far,'window',t-width,t+width,'worst certified upper',outward(max(h for l,h in gaps),True))
