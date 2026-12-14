"""Exploratory XXX profile clusters. Run from any directory using Python, NumPy, SciPy."""
from pathlib import Path
import csv, sys, json
from zipfile import ZipFile
import numpy as np
from scipy.special import entr
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
PREV = HERE.parents[1] / '第三轮'
sys.dont_write_bytecode = True
sys.path[:0] = [str(PREV/'可积性'), str(PREV/'长链')]
import profile_test as hist
import compare as fresh

X = np.linspace(.35, 2.8, 99)
TRAIN = range(50,201,25)
LATE = range(400,801,100)
NEW = range(100,181,20)


def unpack(a):
    return np.stack(((1-2*a[...,2])**2,1-2*a[...,0]),axis=-1)


def snapshots():
    with ZipFile(hist.SOURCE) as z:
        names=sorted(n for n in z.namelist() if n.startswith('horizon-front/') and n.endswith('_p50.csv.gz'))
        assert len(names)==9
        for n in names:
            run=Path(n).name.removesuffix('_p50.csv.gz')
            A=hist.read(z,n)
            B=hist.read(z,n.replace('_p50','_p25'))
            for split,times in [('train',TRAIN),('late',LATE)]:
                for t in times:
                    yield split,run,t,A[t//5],B[t//5]
    for rank,s in [(32,4),(48,8)]:
        A,B=[unpack(fresh.read(p,rank,s)) for p in (2,1)]
        for t in NEW:
            yield 'new',f'N151_D{rank}_s{s}',t,A[2*t],B[2*t]
    A,B=[unpack(fresh.ext(p)) for p in (2,1)]
    for t in NEW:
        yield 'extend','extended',t,A[2*(t-100)],B[2*(t-100)]


def interp(t,A,B):
    x=(np.arange(len(A))+.5)/np.sqrt(t)
    assert x[0]<=X[0] and x[-1]>=X[-1]
    out=np.array([np.interp(X,x,a[:,1]) for a in (A,B)]).T
    assert np.isfinite(out).all()
    return out


def label(v,c):
    return np.argmin(((v[...,None,:]-c)**2).sum(-1),axis=-1)


def fit(v,k):
    # Deterministic farthest-first seeds, then Lloyd updates.
    v=v.reshape(-1,2)
    c=v[[np.argmax(v[:,1])]]
    while len(c)<k:
        d=((v[:,None]-c)**2).sum(-1).min(1)
        c=np.vstack([c,v[np.argmax(d)]])
    for _ in range(200):
        j=label(v,c)
        new=np.array([v[j==i].mean(0) for i in range(k)])
        if np.allclose(c,new,atol=1e-14,rtol=0):return new
        c=new
    raise RuntimeError('no convergence')


def f(a):
    y=(1-np.sqrt(np.clip(a,0,1)))/2
    return np.log(2)-entr(y)-entr(1-y)


def q(u):
    return 1-brentq(lambda b:f(b)+f(u)-np.log(2),0.,1.)


def save(name,rows):
    with (HERE/name).open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def analyse(a,b):
    A,z=a.T
    B,w=b.T
    ma,mb,u,v=1-A,1-B,z*z,w*w
    W=B-v-A
    G=f(A)-f(u)-f(B)+f(v)
    assert np.all((W+.35*u-.003<=0)|(G<0))
    return dict(zA=z,zB=w,MA=ma,MB=mb,zA2=u,zB2=v,YB=B-v,W=W,G=G)


def metrics(a,b,x):
    vals=analyse(a,b)
    means={k:v.mean() for k,v in vals.items()}
    return dict(n=len(x),xmin=x.min(),xmax=x.max(),**means,
                Wmin=vals['W'].min(),Gmax=vals['G'].max(),
                Wz=means['W']+q(means['zA']**2),
                Wzz=means['W']+q(means['zA2']),
                Wlinear=means['W']+.35*means['zA2']-.003)


def study():
    data=list(snapshots())
    curves={(r,t):interp(t,a,b) for s,r,t,a,b in data}
    early=[r for s,r,t,_,_ in data if s=='train' and t==50]
    # Each run and time gets one longitudinal curve. No entropy or purity in fitting.
    def pool(runs):
        return np.median([curves[r,t] for r in runs for t in TRAIN],axis=0)
    typical=pool(early)
    def centres(runs,k):
        z=pool(runs)
        c=fit(z,k)
        j=label(z,c)
        return c[np.argsort([np.mean(X[j==i]) for i in range(k)])]
    c=centres(early,4)
    save('centres.csv',[dict(k=k,group=i+1,zA=p[0],zB=p[1]) for k in [3,4,5,6]
                        for i,p in enumerate(centres(early,k))])
    loo={r:centres([v for v in early if v!=r],4) for r in early}
    rows=[];diagnostics=[];threshold=[];profiles=[]
    for s,r,t,a,b in data:
        meta=dict(split=s,run=r,t=t)
        curve=curves[r,t]
        js=label(curve,c)
        current=dict(**meta,agreement=np.mean(js==label(typical,c)),
                     leave_run_agreement=np.mean(js==label(curve,loo[r])) if r in loo else '')
        diagnostics.append(current)
        for xx,(za,zb),j in zip(X,curve,js):
            profiles.append(dict(**meta,x=xx,zA=za,zB=zb,group=j+1))
        x=(np.arange(len(a))+.5)/np.sqrt(t)
        ok=(x>=.35)&(x<=2.8)
        assert np.isfinite(a[ok]+b[ok]).all()
        j=label(np.stack([a[:,1],b[:,1]],axis=-1),c)
        masks={str(i+1):ok&(j==i) for i in range(4)}
        # Same B latitude on the inward and outward sides of the first trough.
        same=ok&(b[:,1]>=.32)&(b[:,1]<=.56)
        masks['negative']=same&(a[:,1]<0)
        masks['positive']=same&(a[:,1]>=0)
        masks['fixed']=(x>=1.2)&(x<=1.6)
        for g,mask in masks.items():
            if mask.any():
                rows.append(dict(**meta,group=g,**metrics(a[mask],b[mask],x[mask])))
        for d in np.flatnonzero(ok):
            threshold.append(dict(**meta,d=d,x=x[d],group=j[d]+1,
                                  **{k:v[0] for k,v in analyse(a[d:d+1],b[d:d+1]).items()}))
    save('profiles.csv',profiles)
    save('stability.csv',diagnostics)
    save('snapshots.csv',rows)
    save('sites.csv',threshold)
    summary=[]
    for s in ['train','late','new','extend']:
        for g in ['1','2','3','4','negative','positive','fixed']:
            sub=[r for r in rows if r['split']==s and r['group']==g]
            if not sub:continue
            # One mean per run. Never count correlated sites as independent samples.
            keys=['MA','MB','zB2','YB','W','G','Wz','Wzz','Wlinear']
            byrun=np.array([np.mean([[v[k] for k in keys] for v in sub if v['run']==r],axis=0)
                            for r in sorted(set(v['run'] for v in sub))])
            summary.append(dict(split=s,group=g,runs=len(byrun),snapshots=len(sub),
                                **dict(zip(keys,byrun.mean(0))),
                                W_run_lo=byrun[:,4].min(),W_run_hi=byrun[:,4].max(),
                                W_snapshot_lo=min(v['W'] for v in sub),
                                W_site_lo=min(v['Wmin'] for v in sub),
                                G_site_hi=max(v['Gmax'] for v in sub)))
    save('summary.csv',summary)


if __name__=='__main__':
    study()
