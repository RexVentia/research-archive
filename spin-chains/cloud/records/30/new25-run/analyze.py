"""Outward enclosures for the original fixed tilts, from verified restart CSVs."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
import csv,sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'work24'))
import sharp_gap,latecheck as core
from split_sharp import sharp
sharp_gap.enable()
priorread,priorradius=core.read,core.radius
def records(name):
    if not name.exists():return {}
    with name.open() as f:return {F(r['t']):r for r in csv.DictReader(f) if r.get('wall_s') and r.get('u29')}
def configure(first,ra=None,rb=None):
    @cache
    def initial(p):
        if first==100:return core.start(p)
        return priorradius(priorread(p)[F(120)],F(120),p)
    def radius(row,t,p):
        return (initial(p)+F(row['range_error'])+F(row['discard_error'])+
                F(2,10**6)+sharp(114,30,t-first,F(p,4)))
    def read(p):
        r=(ra or (118 if first==100 else 100)) if p==2 else (rb or (96 if first==100 else 84))
        return records(folder/f'run_{first}_{p}_114_30_{r}.csv')
    core.radius,core.read=radius,read
if __name__=='__main__':
    first,lo,hi,step,ds,pieces=sys.argv[1:7]
    lo,hi,step=map(F,(lo,hi,step));first=int(first)
    vals=list(map(int,ds.split(',')));configure(first)
    times=sorted(t for t in set(core.read(1))&set(core.read(2)) if lo<=t<=hi and ((t-lo)/step).denominator==1)
    out=folder/(sys.argv[7] if len(sys.argv)>7 else f'scan_{first}.csv')
    core.output(times,vals,int(pieces),out)
