"""Explore a sufficient three-term bound on the archived finite-chain data."""
import csv
import gzip
import math
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parents[2]/'资料库原件/Arrival_and_Order_Evidence.zip'
k=math.sqrt(4*math.log(2)/math.pi)
profile=solve_ivp(lambda x,v:(k*v[1],-k*v[0]+x*v[2],-x*v[1]),
                  (0,50),(1.,0.,0.),method='DOP853',rtol=1e-12,atol=1e-14,dense_output=True)
assert profile.success


def read(z,name):
    rows=np.full((201,101,2),np.nan)
    with z.open(name) as raw,gzip.open(raw,'rt') as f:
        for r in csv.DictReader(f):
            j,d=int(r['theta'])//5,int(r['d'])
            rows[j,d]=[(1-2*float(r['small_eigenvalue']))**2,1-2*float(r['occupation'])]
    return rows


def shell(R,A,B):
    s=np.arange(201)*5/R**2
    q=(2.7*np.exp(-2.3*s)-2.3*np.exp(-2.7*s))/.4
    d=np.arange(R,2*R)
    t=R**2*s[1:,None]
    lo=d[None,:]/np.sqrt(t)
    hi=(d+1)[None,:]/np.sqrt(np.maximum(t-5,1))
    hi[0,:]=lo[0,:]  # first cell is assigned the trivial zero bound below
    assert hi.max()<50
    lower=np.maximum(0,np.abs(profile.sol(((lo+hi)/2).ravel())[0].reshape(lo.shape))-k*(hi-lo)/2-1e-8)**2
    lower[0,:]=0
    x=np.maximum(A[:-1,d,0],A[1:,d,0])
    y=1-np.minimum(B[:-1,d,0],B[1:,d,0])
    z=np.maximum(0,np.maximum(B[:-1,d,1]**2,B[1:,d,1]**2)-lower)
    weights=-np.diff(q)[:,None]*np.isfinite(x+y+z)/R
    mass=1-weights.sum()
    terms=[np.nansum(weights*v) for v in (x,y,z)]
    return [*terms,mass,sum(terms)+2*mass]


if __name__=='__main__':
    with ZipFile(SOURCE) as z,(HERE/'profile_test.csv').open('w',newline='') as f,(HERE/'shape.csv').open('w',newline='') as h:
        out=csv.writer(f)
        out.writerow('run R A_length_squared B_impurity B_z_excess missing_mass cost'.split())
        shape=csv.writer(h)
        shape.writerow('run theta count B_z_rms B_impurity A_length_squared'.split())
        for name in sorted(z.namelist()):
            if not name.startswith('horizon-front/') or not name.endswith('_p50.csv.gz'):
                continue
            A=read(z,name)
            B=read(z,name.replace('_p50','_p25'))
            run=Path(name).name.removesuffix('_p50.csv.gz')
            for R in range(8,34):
                out.writerow([run,R,*shell(R,A,B)])
            for t in (25,50,100,200,400,800,1000):
                i=t//5
                x=(np.arange(101)+.5)/np.sqrt(t)
                mask=(.5<=x)&(x<=2.5)&np.isfinite(A[i,:,0]+B[i,:,0])
                if not mask.any():
                    continue
                diff=B[i,mask,1]-profile.sol(x[mask])[0]
                shape.writerow([run,t,int(mask.sum()),np.sqrt(np.mean(diff**2)),
                                np.mean(1-B[i,mask,0]),np.mean(A[i,mask,0])])
