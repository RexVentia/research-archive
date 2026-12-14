"""Recompute outwards-rounded finite-distance signs from either set of MPS records."""
import argparse,csv,sys
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'shortpaper-d15'))
import decide as dec
from local_bounds import exp_pos
from energy import energy_strang,sqceil
from charge import charge_constant
ROOT=Path(__file__).resolve().parent
@lru_cache(maxsize=None)
def tail(n,t,p):
    # exp(mu) on a rational menu; choose with floats, verify the chosen value exactly.
    from math import sinh,log,exp
    cand=[F(q,20) for q in range(22,101)]
    def f(z):
        z=float(z);beta=(z-1/z)/2
        return -log(z)*(n-1)+beta*float(t)-2*log(beta)
    z=min(cand,key=f);beta=(z-1/z)/2
    c=sqceil(p*(1-p)/2)
    # exp_pos has maximum exponent k+1 in its geometric tail.
    k=max(230,int(beta*t)+50)
    return c*(exp_pos(beta*t,k)[1]-1-beta*t)/beta**2/z**(n-1)
@lru_cache(maxsize=None)
def split(n,s,t,p):
    return energy_strang(n,s,t,p,charge_constant(p))
def qround(x):
    return F(-((-x.numerator*10**15)//x.denominator),10**15)
def radius(row,n,s):
    t=F(row['t']);p=F(row['p'])
    return F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+qround(split(n,s,t,p))+qround(tail(n,t,p))
dec.radius=radius
def source(pnum,legacy):
    n,s,r=(92,136,36) if legacy else (102,86,58 if pnum==2 else 48)
    folder=(ROOT.parent/'shortpaper-d15') if legacy else ROOT
    rows={F(r['t']):dict(r,p=F(pnum,4)) for r in csv.DictReader(open(folder/f'run_{pnum}_{n}_{s}_{r}.csv'))}
    return n,s,rows
def scan(start,stop,first,last,oldA=False,oldB=False):
    nA,sA,ar=source(2,oldA);nB,sB,br=source(1,oldB)
    ts=sorted(t for t in ar.keys()&br.keys() if start<=t<=stop)
    for d in range(first,last+1):
        for t in ts:
            a=ar[t];b=br[t]
            al,ah=dec.asym(a,nA,sA,d);bl,bh=dec.asym(b,nB,sB,d)
            yield d,t,al-bh,ah-bl,radius(a,nA,sA),radius(b,nB,sB)
def outlo(x):return float((x*10**8).__floor__()/10**8)
def outhi(x):return float((x*10**8).__ceil__()/10**8)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('start',type=F);p.add_argument('stop',type=F)
    p.add_argument('first',type=int);p.add_argument('last',type=int)
    p.add_argument('--old-a',action='store_true');p.add_argument('--old-b',action='store_true')
    a=p.parse_args(); print('d,theta,G_lower,G_upper,E_A_upper,E_B_upper')
    for d,t,l,h,ea,eb in scan(a.start,a.stop,a.first,a.last,a.old_a,a.old_b):
        print(','.join(map(str,(d,t,outlo(l),outhi(h),outhi(ea),outhi(eb)))),flush=True)
