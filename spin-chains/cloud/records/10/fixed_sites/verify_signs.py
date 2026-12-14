"""Validate displayed sign witnesses, count disjoint opposite-sign intervals and show the smallest margin."""
import csv
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parent
with (root/'fixed_site_signs.csv').open() as f:
    records=list(csv.DictReader(f))
for d in (0,1):
    vals=sorted((F(x['theta']),F(x['gap_lo']),F(x['gap_hi'])) for x in records if int(x['distance'])==d)
    assert len(vals)==(5 if d==0 else 13)
    before=1; flips=0; margin=None
    for t,lo,hi in vals:
        assert lo<=hi and lo*hi>0,(d,t,lo,hi)
        after=1 if lo>0 else -1
        if after != before: flips+=1
        before=after
        h=min(abs(lo),abs(hi))
        margin=h if margin is None else min(h,margin)
    assert flips==len(vals),(d,flips)
    print(f'd={d}: at least {flips} sign changes by {vals[-1][0]}, min endpoint margin {float(margin):.8g} nats')
