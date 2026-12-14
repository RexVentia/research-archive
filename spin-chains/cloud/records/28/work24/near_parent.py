"""Monotone clamped parent maps with one-site re-registration."""
from pathlib import Path
from csv import DictReader,writer
from fractions import Fraction as F
folder=Path(__file__).resolve().parent
for time in (60,70,80,90,100,110,120):
    source=folder/f'shell_{time}.csv'
    if not source.exists():continue
    with source.open() as f: rows=list(DictReader(f))
    parents={int(r['parent']):F(r['parent_hi']) for r in rows}
    low=min(parents);high=max(parents)
    # DP: largest feasible minimal increase with nondecreasing parent and the old endpoints.
    # Choosing one parent per child proves inheritance; a parent need not be selected.
    states={low:(F(1),[])}
    for j,r in enumerate(rows):
        ref=int(r['parent']);candidates=range(max(low,ref-1),min(high,ref+1)+1)
        if j==0:candidates=[low]
        if j==len(rows)-1:candidates=[high]
        nxt={}
        for p in candidates:
            z=F(r['m_lo'])-parents[p]
            admiss=[(min(v[0],z),v[1]+[p]) for old,v in states.items() if old<=p]
            if admiss:nxt[p]=max(admiss,key=lambda v:v[0])
        states=nxt
    g,sel=max(states.values(),key=lambda z:z[0])
    print(time,float(g),sel)
    with (folder/f'near_parent_{time}.csv').open('w') as f:
        w=writer(f);w.writerow(['d','canonical','selected','m_child_lower','m_parent_upper','gain_lower'])
        for r,p in zip(rows,sel):
            w.writerow([int(r['d']),int(r['parent']),p,r['m_lo'],float(parents[p]),float(F(r['m_lo'])-parents[p])])
