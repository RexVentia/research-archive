"""Test the new subleading coefficient against earlier configuration-path sums."""
from pathlib import Path
import cmath
import csv
root=Path(__file__).resolve().parent
src=root/'configuration-path-reference.csv'
with src.open() as f, (root/'subleading-check.csv').open('w',newline='') as out:
    writer=csv.writer(out)
    writer.writerow(('p','t','d','first_order_error','second_order_error','second_order_times_d2','K16_to_K20'))
    for row in csv.DictReader(f):
        p=float(row['half_line_p']);t=float(row['t']);d=int(row['d'])
        ratio=complex(float(row['ratio_real']),float(row['ratio_imag']))
        base=cmath.exp(-1j*t)
        corr=(-t*t/4+1j*(.5+2*p)*t)/d
        e1=abs(ratio-base);e2=abs(ratio-base*(1+corr))
        writer.writerow((p,t,d,e1,e2,d*d*e2,row['change_from_K16']))
        if t<=1:
            assert e2*d*d<2.55 and e2<e1/8
