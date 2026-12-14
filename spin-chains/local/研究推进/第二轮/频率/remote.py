"""Test fixed time weights on historical XXX trajectories. Exploratory, without MPS error bounds."""
import csv
import gzip
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.special import gammaincc

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2]/'资料库原件/Arrival_and_Order_Evidence.zip'


def read(z,name):
    vals = np.full((201,66),np.nan)
    with z.open(name) as raw, gzip.open(raw,'rt',encoding='utf-8') as f:
        for row in csv.DictReader(f):
            t,d = int(row['theta']),int(row['d'])
            if d>=vals.shape[1] or t>1000:
                continue
            assert t%5==0
            e,y = map(float,(row['small_eigenvalue'],row['occupation']))
            x = 4*e*(1-e)
            vals[t//5,d] = x if 'p50' in name else 4*y*(1-y)-x
    return vals


def groups(z):
    for name in sorted(z.namelist()):
        if name.startswith('horizon-front/') and name.endswith('_p50.csv.gz'):
            w = read(z,name)+read(z,name.replace('_p50','_p25'))-1
            assert np.nanmax(abs(w))<=1.00000001
            yield Path(name).stem.removesuffix('_p50'),w


def test():
    with ZipFile(SOURCE) as z:
        runs=list(groups(z))
    rows=[]
    filters = [(r,k,0) for r in (2,3) for k in (1,2,4,8)]
    filters.extend((5,k,0) for k in (32,64,128,256,1024))
    filters.append((5,256,5))
    for d in range(6,66):
        for rate,k,shift in filters:
            lam = k/(d**2/rate+shift)
            # The smaller endpoint is a numerical choice. It does not bound
            # the true signal between samples.
            surv = gammaincc(k,lam*np.arange(0,1001,5))
            weights = -np.diff(surv)
            estimates=[]
            for name,w in runs:
                cells = np.minimum(w[:-1,d],w[1:,d])
                seen = np.isfinite(cells)
                mass = weights[seen].sum()
                covered = cells[seen]@weights[seen]
                estimates.append((covered-(1-mass),1-mass,name))
            worst,missing,mode = min(estimates)
            rows.append(dict(d=d,rate=rate,k=k,shift=shift,worst=worst,best=max(a[0] for a in estimates),missing=missing,mode=mode,
                             largest_missing=max(a[1] for a in estimates),runs=len(runs)))
    with (HERE/'remote.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for rate,k,shift in filters:
        selected=[r for r in rows if r['rate']==rate and r['k']==k and r['shift']==shift]
        positive=[r['d'] for r in selected if r['worst']>0]
        print(rate,k,shift,positive)


if __name__=='__main__':
    test()
