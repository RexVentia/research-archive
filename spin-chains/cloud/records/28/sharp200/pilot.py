import numpy as np
from scipy.optimize import minimize_scalar, brentq
from pathlib import Path
import math,csv,gzip
from scipy.special import xlogy,xlog1py

def read_rows(root):
    res=[]
    for fn in sorted((Path(root)/'horizon-front').glob('*p50.csv.gz')):
        pair=[]
        for f in [fn,fn.parent/fn.name.replace('p50','p25')]:
            with gzip.open(f,'rt') as fp:rec={int(r['d']):(r['occupation'],r['small_eigenvalue']) for r in csv.DictReader(fp) if float(r['theta'])==200}
            pair.append(rec)
        for d in range(14,28):
            res.append((fn.name.split('_p50')[0],d,pair[0][d],pair[1][d]))
    return res
def coords(center):
    y,l=map(float,center)
    z=abs(1-2*y);r=1-2*l;b=math.sqrt(max(0,r*r-z*z))
    return z,b
def ent(z):
    q=(1-z)*.5
    return -xlogy(q,q)-xlog1py(1-q,-q)
def endpoints(center,e,mode,hi):
    z,b=coords(center); s=np.sqrt(max(0,1-z*z-b*b))
    if e==0:return float(ent(z)-ent(math.hypot(z,b))),(z,b)
    def fun(a):
        if mode=='T':
            db=np.sqrt(np.maximum(0,4*e*e-(a-z)**2));bb=np.minimum(np.sqrt(1-a*a),b+db) if hi else np.maximum(0,b-db)
        else:
            rho=np.sqrt(np.maximum(0,1-a*a));rho0=np.sqrt(1-z*z)
            co=np.minimum(1,np.maximum(-1,(1-2*e*e-a*z)/np.maximum(rho*rho0,1e-80)))
            si=np.sqrt(np.maximum(0,1-co*co))
            if hi:
                bb=rho*np.where(rho0*co<=b,1,(b*co+s*si)/rho0)
            else:
                bb=rho*np.maximum(0,(b*co-s*si)/rho0)
        return ent(a)-ent(np.minimum(1,np.hypot(a,bb))),bb
    if mode=='T':
        l=max(0,z-2*e);r=min(1,z+2*e)
    else:
        co=1-2*e*e;si=2*e*np.sqrt(1-e*e);sr=np.sqrt(1-z*z)
        l=max(0,z*co-sr*si);r= 1 if z>=co else z*co+sr*si
    grid=np.linspace(l,r,81);v=fun(grid)[0];i=np.argmax(v) if hi else np.argmin(v)
    seek=max if hi else min
    best=(v[i],grid[i])
    if r>l:
        m=minimize_scalar(lambda x:(-1 if hi else 1)*fun(x)[0],bounds=(grid[max(0,i-1)],grid[min(len(grid)-1,i+1)]),method='bounded',options={'xatol':2e-12})
        best=seek(best,(fun(m.x)[0],m.x))
    return float(best[0]),(float(best[1]),float(fun(best[1])[1]))
if __name__=='__main__':
    import sys
    rows=read_rows(sys.argv[1]);res=[]
    for m in ('T','P'):
        dct=[]
        for name,d,a,b in rows:
            def g(e):return endpoints(a,e,m,True)[0]-endpoints(b,e,m,False)[0]
            root=brentq(g,0,.3)
            dct.append((root,name,d))
        print(m,min(dct), sorted((min(x for x in dct if x[1]==n) for n in set(x[1] for x in dct))),flush=True)
