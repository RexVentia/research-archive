"""Certified smaller starting radii for the published 50/100 checkpoints."""
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import csv
from analyze import folder,sharp,core
from continue_witness import refined_start,tail,errors
from decide import sqrtb

def fetch_row(path,t):
    with path.open() as f:return next(r for r in csv.DictReader(f) if F(r['t'])==t)

@cache
def initial_saving(p):
    q=F(p,4);e=F(4,10**6)+tail(72,F(50),q)
    for s,rank,end,time in ((144,36,40,40),(192,48,50,10)):
        path=folder.parent/'next-certs'/'next-shell'/f'run_{p}_72_{s}_{rank}.csv'
        r=fetch_row(path,F(end))
        e+=F(r['range_error'])+F(r['discard_error'])+sharp(72,s,F(time),q)
    return max(F(0),refined_start(p,True)-e)

@cache
def verified_start(p):
    q=F(p,4);work=folder.parent/'work24'
    def original(t):
        _,parts=errors(p,F(t),local=True)
        return sum(parts[:2])+sharp(114,60,F(t-50),q)+F(1,10**12)
    val=original(100)
    rank=94 if p==2 else 76
    r=fetch_row(work/f'refine_{p}_114_42_{rank}.csv',100)
    with (work/'bridge.csv').open() as f:
        distance=next(F(row['state_distance']) for row in csv.DictReader(f) if int(row['pnum'])==p)
    val=min(val,original(90)+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+sharp(114,42,F(10),q)+distance)
    b=folder.parent/'new-prefix'/'regenerate'/f'bridge_{p}.csv'
    if b.exists():
        with b.open() as f:
            ready=[F(row['transfer_radius']) for row in csv.DictReader(f) if row.get('transfer_radius')]
        if ready:val=min(val,*ready)
    return val-initial_saving(p)
