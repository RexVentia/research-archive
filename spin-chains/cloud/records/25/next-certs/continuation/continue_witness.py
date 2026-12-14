"""Finite-halfline restart from the published rank-48 50 state. Halfline term kept separate."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import csv,sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'next-shell'))
from verify_refined import radius as start_radius
sys.path.insert(0,str(root/'next-distance'))
from check import tail
from energy import energy_strang
from charge import charge_constant
import fine
@lru_cache(None)
def refined_start(p,charge):
    q=F(p,4); parts=[F(4,10**6),tail(72,F(50),q)]
    for ss,rank,end,duration in [(144,36,40,40),(192,48,50,10)]:
        with (root/f'next-shell/run_{p}_72_{ss}_{rank}.csv').open() as f:
            row=next(r for r in csv.DictReader(f) if F(r['t'])==end)
        parts.append(F(row['range_error'])+F(row['discard_error']))
        parts.append(energy_strang(72,ss,F(duration),q,charge_constant(q) if charge else None))
    return min(start_radius(p,50),sum(parts))
@lru_cache(None)
def errors(p,t,local=False,charge=True):
    n=114;s=60;r=58 if p==2 else 48
    rows={F(row['t']):row for row in csv.DictReader((root/'continuation'/f'run_{p}_{n}_{s}_{r}.csv').open())}
    row=rows[t];E0=refined_start(p,charge)
    # Stronger bound obtained by comparison to the longer *finite* exact trajectory at T50.
    # Its truncation by the shorter open chain has the same proof and no larger bound than
    # the archived shorter-chain tail. Subsequent steps telescope along the exact longer-chain trajectory.
    parts=(E0,F(row['discard_error'])+F(row['range_error'])+F(2,10**6),
           energy_strang(n,s,t-50,F(p,4),charge_constant(F(p,4)) if charge else None),
           tail(n,t,F(p,4)) if not local else F(0))
    return row,parts
def check_one(t,ds,pieces=120):
    target=[]
    for p in (2,1):
        row,parts=errors(p,t)
        E=sum(parts)+F(1,10**12)
        fine.radius=lambda row,n,s:E
        target.append((E,[fine.asym(row,114,60,d,pieces=pieces) for d in ds]))
    (ra,a),(rb,b)=target
    return [(d,t,float(F(((lo-bh)*10**8).__floor__(),10**8)),float(F(((hi-bl)*10**8).__ceil__(),10**8)),float(F((ra*10**8).__ceil__(),10**8)),float(F((rb*10**8).__ceil__(),10**8))) for d,(lo,hi),(bl,bh) in zip(ds,a,b)]
if __name__=='__main__':
    for t in map(F,sys.argv[1:]):
        for row in check_one(t,[23,24]):print(*row,sep=',',flush=True)
