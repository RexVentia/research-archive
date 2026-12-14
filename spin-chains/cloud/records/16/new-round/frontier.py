"""Infer sharp outermost negative-site brackets from the outward entropy enclosures."""
import csv
from fractions import Fraction as F
from pathlib import Path
from itertools import groupby
here=Path(__file__).resolve().parent
with (here/'entropy'/'interface_cells.csv').open() as f:
    rows=list(csv.DictReader(f))
with (here/'entropy'/'interface_summary.csv').open() as f:
    tail=next(r for r in csv.DictReader(f) if r['region']=='d>=30')
assert F(tail['G_lower'])>0
with (here/'entropy'/'outer_positive.csv').open() as f:
    # This separate verification covers every real time, including the cells
    # that the coarser interpolation left unresolved beyond the ninth site.
    outer=list(csv.reader(f))[1:]
    assert len(outer)==21 and min(F(row[-1]) for row in outer)>0
brackets=[]
for t, group in groupby(sorted(rows,key=lambda w:F(w['from_theta'])),
                         key=lambda r:F(r['from_theta'])):
    cells=list(group)
    assert sorted(int(r['site']) for r in cells)==list(range(3,30))
    low=max(int(r['site']) for r in cells if F(r['G_upper'])<0)
    high=max(int(r['site']) for r in cells if int(r['site'])<=9 and F(r['G_lower'])<0)
    brackets.append((t,F(cells[0]['to_theta']),low,high))
assert len(brackets)==128
for tt,required in [(F(16),9),(F(35,2),8),(F(153,8),9)]:
    enclosing=[(a,b) for t,u,a,b in brackets if t<=tt<=u]
    assert any(a==b==required for a,b in enclosing)
compressed=[]
for bounds,group in groupby(brackets,key=lambda r:r[2:]):
    rr=list(group);compressed.append((rr[0][0],rr[-1][1],*bounds))
with (here/'outermost.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['start','end','furthest_lower','furthest_upper'])
    w.writerows(compressed)
print('exact width-zero time cells:',sum(a==b for t,u,a,b in brackets),'out of',len(brackets))
