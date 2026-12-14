"""Rigorous one-site entropy and m enclosures at late candidate times."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import isqrt
import sys,csv
folder=Path(__file__).resolve().parent
base=folder.parent/'next-certs'
sys.path.insert(0,str(base/'continuation'))
from continue_witness import errors, energy_strang,charge_constant
import fine
from decide import ceilD,entropy
sys.path.insert(0,str(folder.parent/'next-geo'))
from echo import product_bound
from bell_sites import bounds as mbounds
import bell_sites

def outward(x,above,scale=10**8):
    return (-((-x*scale).__floor__()) if above else (x*scale).__floor__())/scale
@cache
def start(p):
    _,prior=errors(p,F(100),local=True)
    return sum(prior)+F(1,10**12)
@cache
def localcut(t,d):
    stop=int(t.__ceil__())
    return product_bound(114,d,stop,F(1,2))
def read(p):
    r=78 if p==2 else 64
    with (folder/f'run_{p}_114_50_{r}.csv').open() as f:
        return {F(z['t']):z for z in csv.DictReader(f) if z['wall_s']}
def radius(row,t,p):
    return start(p)+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+energy_strang(114,50,t-100,F(p,4),charge_constant(F(p,4)))
def output(times,ds,k,out,half=F(0),simple=False):
    dataA,dataB=read(2),read(1)
    with out.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','theta','half_width','G_lower','G_upper','radius_A','radius_B','finite_volume_trace','subdivisions'))
        for t in times:
            if t not in dataA or t not in dataB:continue
            a,b=dataA[t],dataB[t]
            raw=(radius(a,t,2),radius(b,t,1));rs=[v+half*F(1,2) for v in raw]
            for d in ds:
                cut=localcut(t+half,d)
                if cut>=F(1,2):continue
                er=4*entropy(ceilD(cut))[1]
                fine.radius=lambda row,n,s:rs[0]
                al,ah=fine.asym(a,114,50,d,pieces=k)
                fine.radius=lambda row,n,s:rs[1]
                bl,bh=fine.asym(b,114,50,d,pieces=k)
                w.writerow([d,str(t),str(half),outward(al-bh-er,False),outward(ah-bl+er,True),*[outward(v,True) for v in rs],outward(cut,True,10**16),k]);f.flush()
if __name__=='__main__':
    lo,hi=map(F,sys.argv[1:3]);k=int(sys.argv[3]);ds=tuple(map(int,sys.argv[4].split(',')))
    times=[F(n,2) for n in range(int(2*lo),int(2*hi)+1)]
    output(times,ds,k,folder/sys.argv[5],F(sys.argv[6]) if len(sys.argv)>6 else F(0))
