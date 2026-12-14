"""All available late snapshots and a separate exact test of the two proposed targets."""
from pathlib import Path
import sys,csv
from zipfile import ZipFile
from fractions import Fraction as F
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第三轮/可积性'))
import profile_test as hist

def save(name,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader();w.writerows(rows)

def exact():
    table={}
    with (HERE.parents[1]/'第三轮/严格比较/late.csv').open() as f:
        for r in csv.DictReader(f):
            t,d,p=F(r['t']),int(r['d']),int(r['pnum'])
            k=t,d,p
            table[k]=max(F(0),table.get(k,0),F(r['component_lower']))
    rows=[]
    for i in range(271,281):
        t=F(i,2)
        ds=[d for d in range(30) if 72*i<=25*(2*d+1)**2<=128*i]
        A,B=[sum(table[t,d,p] for d in ds)/len(ds) for p in (2,1)]
        assert (A>=F('.4') and B>=F('.7'))==(i<=279)
        rows.append(dict(t=str(t),first=min(ds),last=max(ds),MA_lower=str(A),B_loss_upper=str(1-B),W_lower=str(A+B-1)))
    save('targets.csv',rows)

def runs():
    with ZipFile(hist.SOURCE) as z:
        for n in sorted(z.namelist()):
            if n.startswith('horizon-front/') and n.endswith('_p50.csv.gz'):
                yield Path(n).name.removesuffix('_p50.csv.gz'),hist.read(z,n),hist.read(z,n.replace('_p50','_p25'))

def survey():
    rows=[]
    for name,A,B in runs():
        for i in range(5,len(A)):
            t=i*5
            x=(np.arange(A.shape[1])+.5)/np.sqrt(t)
            mask=(1.2<=x)&(x<=1.6)
            if not np.isfinite(A[i]).any():continue
            assert np.isfinite(A[i,mask]).all() and np.isfinite(B[i,mask]).all()
            M=1-A[i,:,0];loss=1-B[i,:,0]+B[i,:,1]**2
            w=M-loss
            b=B[i,:,1]
            crosses=np.where((b[:-1]>.4)&(b[1:]<=.4))[0]
            j=crosses[0]
            pos=j+.5+(b[j]-.4)/(b[j]-b[j+1])
            rows.append(dict(run=name,t=t,n=int(mask.sum()),first=int(np.where(mask)[0][0]),last=int(np.where(mask)[0][-1]),
                  MA=M[mask].mean(),loss=loss[mask].mean(),W=w[mask].mean(),minimum=w[mask].min(),cross=pos))
    save('all_slices.csv',rows)
    fits=[]
    for name in sorted({v['run'] for v in rows}):
        r=[v for v in rows if v['run']==name]
        t,x=np.array([[v['t'],v['cross']] for v in r]).T
        train=(t>=50)&(t<=200);test=t>=400
        slope,base=np.polyfit(np.log(t[train]),np.log(x[train]),1)
        def err(alpha):
            c=np.exp(np.mean(np.log(x[train])-alpha*np.log(t[train])))
            return np.sqrt(np.mean((c*t[test]**alpha/x[test]-1)**2))
        fits.append(dict(run=name,stop=int(t.max()),train=int(train.sum()),test=int(test.sum()),alpha_fit=slope,
                     fit_rmse=err(slope),half_rmse=err(.5),two_thirds_rmse=err(2/3),one_rmse=err(1)))
    save('powers.csv',fits)
    for start in (25,50,400,805):
        r=[v for v in rows if v['t']>=start]
        if r:print(start,len(r),len({v['run'] for v in r}),min(v['MA'] for v in r),max(v['loss'] for v in r),min(v['W'] for v in r),min(v['minimum'] for v in r),max(v['last'] for v in r))
    for key in list(fits[0])[4:]:print(key,min(v[key] for v in fits),max(v[key] for v in fits))
if __name__=='__main__':
    exact();survey()
