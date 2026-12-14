"""Verify contiguous-cell certificates and compose with existing signed-node upper bounds."""
import csv,glob
from pathlib import Path
from fractions import Fraction as F
cd=Path(__file__).resolve().parent
old={int(r['d']):r for r in csv.DictReader((cd.parent/'next-time/first_brackets.csv').open())}
with (cd/'prefix_summary.csv').open('w',newline='') as out:
    w=csv.writer(out);w.writerow(('d','nonnegative_through','all_cells_G_lower','previous_end','known_negative_upper'))
    for path in sorted(cd.glob('first_new_*.csv')):
        d=int(path.stem.split('_')[-1]);t=F(9);margin=F(1)
        for r in csv.DictReader(path.open()):
            assert int(r['d'])==d and F(r['l'])==t and F(r['r'])==t+F(1,64)
            val=F(r['G_lower'])
            if val<=0:break
            margin=min(margin,val);t=F(r['r'])
        oo=old.get(d,{})
        w.writerow((d,str(t),float(margin),oo.get('positive_through',''),oo.get('negative_witness_at_or_before','')))
