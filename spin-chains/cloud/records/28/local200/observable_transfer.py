"""Finite set of two-copy prefix observables, sufficient for exact half-line shell transfer."""
import math,csv,sys
from fractions import Fraction as F
from final_suffix import below,above,tail_H,ROOT
for suffix in ('','52','52_cluster'):
    src=ROOT/('exact_suffix'+suffix+'.csv')
    if not src.exists():continue
    with src.open() as f,(ROOT/('observable_transfer'+suffix+'.csv')).open('w') as out:
        w=csv.writer(out);w.writerow(['d','max_signed_loss_for_positive_m_exclusive','max_signed_loss_for_parent_gain_exclusive','extra_halfline_tail'])
        for row in csv.DictReader(f):
            d=int(row['d']);R=int(row['R']);tax=4*tail_H(d,R)
            w.writerow([d,float(below(F(row['m_at_zero'])-tax)),float(below(F(row['gain_at_zero'])-tax)),float(above(tax))])
