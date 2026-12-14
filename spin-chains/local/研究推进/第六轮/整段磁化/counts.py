"""Read the existing full Z-count histograms. Average over the whole SAME block in both states."""
from pathlib import Path
import numpy as np,csv,math
from collections import defaultdict
from scipy.special import entr
D=Path(__file__).resolve().parent
def rows(f):
    with f.open() as h:yield from csv.DictReader(h)
def h(z):return entr((1+z)/2)+entr((1-z)/2)
def C(a):return h(a[...,2])-h(np.linalg.norm(a,axis=-1))
def load(p):
    return {(int(r['t']),int(r['d'])):np.array([2*float(r['cre']),-2*float(r['cim']),1-2*float(r['y'])])
        for r in rows(D.parents[1]/f'第五轮/远区关联/N431_D24_s3_p{p}.csv')}
A,B=load(2),load(1)
hist={}
for r in rows(D.parent/'纵向/blocks.csv'):
    t,d,k=map(int,(r['t'],r['d'],r['radius']))
    hist.setdefault((t,d,k),np.zeros(2*k+2))[int(r['negative'])+int(r['neighbors'])]+=float(r['probability'])
out=[]
for (t,d,k),p in sorted(hist.items()):
    assert abs(p.sum()-1)<1e-9 and min(p)>-1e-12
    p=p.clip(0);p/=p.sum()
    n=2*k+1;x=np.arange(n+1)/n
    if any((t,i) not in g for i in range(d-k,d+k+1) for g in (A,B)):continue
    a,b=[np.array([g[t,i] for i in range(d-k,d+k+1)]) for g in (A,B)]
    assert abs(a[:,2].mean()-p@(1-2*x))<1e-7
    q=np.stack(((p*(1-x))[:-1],(p*x)[1:]))
    cond=entr(q).sum()-entr(q.sum(0)).sum()
    m2=p@(1-2*x)**2
    lap=p@h(1-2*x)+math.log1p(1/n)
    second=h(np.sqrt(m2))+math.log1p(1/n)
    cb=C(b.mean(0));actual=C(b).mean()-C(a).mean()
    assert C(a).mean()<=cond+1e-8 and cond<=lap+1e-8<=second+2e-8 and cb-cond<=actual+1e-8
    out.append([t,d,n,m2,cb,cb-second,cb-lap,cb-cond,actual])
with (D/'whole.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow('t center length M2 CBmean second laplace conditional minusG'.split());w.writerows(out)
print('blocks',len(out),'of',len(hist))
for n in (5,9,17):
    r=[x for x in out if x[2]==n];print(n,[sum(x[i]>0 for x in r) for i in (5,6,7)],len(r))
    for t in (200,250,300,325):
        a=min((x for x in r if x[0]==t),key=lambda x:abs((x[1]+.5)/math.sqrt(t)-1.575))
        print(*[round(z,6) for z in a])
