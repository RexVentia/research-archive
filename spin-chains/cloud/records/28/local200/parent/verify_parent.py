"""Independently regenerate the seven archived m upper and lower bounds from a priori residuals."""
import csv,sys
from fractions import Fraction as F
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'next-shell'))
from verify_refined import radius
import verify as v
r=[radius(p) for p in (2,1)]
rows=[]
for p in (2,1):
    with (base/'next-shell'/f'run_{p}_72_192_48.csv').open() as f:
        rows.append(dict(next(row for row in csv.DictReader(f) if F(row['t'])==50),pnum=p))
v.c.radius=lambda row,n,s:r[2-row['pnum']]
shell=v.shell(50)
computed=v.margins(*rows,shell,F(0))
with (base.parent/'refined_sites.csv').open() as f:
    for d,(lo,hi),row in zip(shell,computed,csv.DictReader(f)):
        assert d==int(row['site']) and F(row['m_lo'])<=lo<=hi<=F(row['m_hi'])
print('All seven inherited parent enclosing intervals checked')
