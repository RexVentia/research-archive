"""Recompute strict half-line one-site entropy enclosures from a short higher-rank continuation."""
import csv,sys
from fractions import Fraction as F
import latecheck as lc
base=lc.read
records={p:base(p) for p in (2,1)}
oldrad=lc.radius;oldstart=lc.start
if (lc.folder/'bridge.csv').exists():
    baked={int(r['pnum']):F(r['transferred_radius']) for r in csv.DictReader((lc.folder/'bridge.csv').open())}
    lc.start=lambda p:min(oldstart(p),baked.get(p,oldstart(p)))

def read(p):
    rank=118 if p==2 else 96
    with (lc.folder/f'sprint_{p}_114_40_{rank}.csv').open() as fh:return {F(r['t']):r for r in csv.DictReader(fh) if r['wall_s']}
def radius(row,t,p):
    start=oldrad(records[p][F(110)],F(110),p)
    return start+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+lc.energy_strang(114,40,t-110,F(p,4),lc.charge_constant(F(p,4)))
lc.read=read;lc.radius=radius
if __name__=='__main__':
    ts=sorted(set(read(1))&set(read(2))) if sys.argv[1]=='all' else [F(z) for z in sys.argv[1].split(',')]
    lc.output(ts,[int(z) for z in sys.argv[2].split(',')],int(sys.argv[3]),lc.folder/sys.argv[4],F(sys.argv[5]) if len(sys.argv)>5 else F(0))
