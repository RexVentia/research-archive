"""Evaluate A and B from distinct runs; classify by the independently chosen split bound."""
import csv, sys
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import check as c
from fine import asym as fine_asym
from local_bounds import strang as basic,local_strang
from energy import energy_strang
from charge import charge_constant
root=Path(__file__).parent
records={
    'Aold':(root.parent/'shortpaper-d15',2,92,136,36),
    'Bold':(root.parent/'shortpaper-d15',1,92,136,36),
    'Anew':(root,2,102,86,58),
    'Bnew':(root,1,102,86,48),
    'Afast':(root/'fast',2,94,58,44),
}
@lru_cache(maxsize=None)
def load(name):
    folder,p,n,s,r=records[name]
    with (folder/f'run_{p}_{n}_{s}_{r}.csv').open() as f:
        data={F(z['t']):dict(z,p=F(p,4)) for z in csv.DictReader(f)}
    return n,s,data
modes={
    'charge':lambda n,s,t,p:energy_strang(n,s,t,p,charge_constant(p)),
    'energy':lambda n,s,t,p:energy_strang(n,s,t,p),
    'prior':lambda n,s,t,p:local_strang(n,s,t),
    'basic':lambda n,s,t,p:basic(n,s,t),
}
def scan(na,nb,tmin,tmax,dmin,dmax,mode,pieces=36):
    c.split.cache_clear()
    c.split=lru_cache(maxsize=None)(modes[mode])
    nA,sA,a=load(na);nB,sB,b=load(nb)
    for d in range(dmin,dmax+1):
        for t in sorted(a.keys()&b.keys()):
            if not tmin<=t<=tmax:continue
            al,ah=fine_asym(a[t],nA,sA,d,pieces=pieces);bl,bh=fine_asym(b[t],nB,sB,d,pieces=pieces)
            yield [na,nb,mode,d,t,c.outlo(al-bh),c.outhi(ah-bl),c.outhi(c.radius(a[t],nA,sA)),c.outhi(c.radius(b[t],nB,sB))]
if __name__=='__main__':
    na,nb,mi,ma,d1,d2,mode=sys.argv[1:8]
    pieces=int(sys.argv[8]) if len(sys.argv)>8 else 36
    print('A,B,split,d,theta,G_lower,G_upper,E_A_upper,E_B_upper')
    for row in scan(na,nb,F(mi),F(ma),int(d1),int(d2),mode,pieces):
        print(','.join(map(str,row)),flush=True)
