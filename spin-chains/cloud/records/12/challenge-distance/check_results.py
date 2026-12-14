"""Check strict signs, and compare overlapping certificates and independent spin-basis estimates."""
import csv
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parent
with (root/'new_distances.csv').open() as src:
    rows = {(F(row['theta']),int(row['distance'])):(F(row['gap_lo']),F(row['gap_hi']))
            for row in csv.DictReader(src)}
past = {(F(2),1):('-0.05710488','-0.05710483'),
        (F(65,4),9):('-0.01210056','-0.01210000'),
        (F(27),12):('-0.02007876','-0.00675564')}
for key,(old_lo,old_hi) in past.items():
    lo,hi = rows[key]
    assert lo<=F(old_hi) and hi>=F(old_lo) and hi<0, (key,lo,hi)
for key in [(F(32),13),(F(35),13),(F(73,2),14)]:
    lo,hi=rows[key]
    assert lo<=hi<0, (key,lo,hi)
with (root/'spin_basis_crosscheck.csv').open() as src:
    for row in csv.DictReader(src):
        key=F(row['theta']),int(row['distance'])
        lo,hi = rows[key]
        val=F(row['gap'])
        assert lo<val<hi,(key,val,lo,hi)
print('Previous independent intervals overlap; the three additional negative signs and the selected spin-basis comparisons pass.')
