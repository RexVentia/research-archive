"""Log-scale transfer and real three-rate test. Exploratory only, no MPS error closure."""
import csv,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.special import gammainc,gamma
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第二轮/频率'))
from remote import groups,SOURCE

def kernel(which):
    if which=='pair':a,b=[2.3,2.7],[1.,-1.]
    else:a,b=[4.5,5.5,6.5],[.91**2,-1.82,1.]
    a,b=map(np.array,(a,b))
    return a,b/sum(b/a)

def cdf(x,a,b):
    # X=U/sqrt(S), U uniform from 1 to 2, S has normalized density g.
    Z=x[...,None]
    l=a/Z.clip(1e-60)**2
    return np.where(x>0,np.sum(b/a*(Z/np.sqrt(a)*gamma(1.5)*(gammainc(1.5,4*l)-gammainc(1.5,l))
                      -np.exp(-l)+2*np.exp(-4*l)),axis=-1),0.)

def save(name,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

def main():
    with ZipFile(SOURCE) as z:runs=list(groups(z))
    assert len(runs)==9
    dist=[];times=[]
    for key in ['pair','three']:
        a,b=kernel(key)
        for R in range(5,34):
            S=np.arange(201)[:,None]*5/R**2
            mass=-np.diff(np.exp(-S*a)@(b/a))
            assert min(mass)>-1e-13
            vals=[];holes=[]
            for _,w in runs:
                y=np.minimum(w[1:,R:2*R],w[:-1,R:2*R])
                vals.append(mass@np.nan_to_num(y,nan=-1.).mean(axis=1))
                holes.append(1-mass@np.isfinite(y).mean(axis=1))
            dist.append(dict(test=key,R=R,low=min(vals),high=max(vals),missing_max=max(holes)))
        for t in range(5,801,5):
            edges=np.arange(67)/np.sqrt(t)
            m=np.diff(cdf(edges,a,b))
            assert min(m)>-1e-11 and abs(cdf(np.array(1e6),a,b)-1)<1e-10
            vals=[];holes=[]
            for _,w in runs:
                y=w[t//5]
                vals.append((1+np.nan_to_num(y,nan=-1.))@m-1)
                holes.append(1-np.isfinite(y)@m)
            times.append(dict(test=key,t=t,low=min(vals),high=max(vals),missing_max=max(holes)))
        print(key,'all nine positive R',[v['R'] for v in dist if v['test']==key and v['low']>0])
        print([r for r in times if r['test']==key and r['t'] in (25,100,200,400,600,800)])
    save('distance.csv',dist);save('time.csv',times)
if __name__=='__main__':main()
