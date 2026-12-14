"""Individual signed nodes using only the prior global half-line tail."""
from continue_witness import check_one
from fractions import Fraction as F
from pathlib import Path
import csv
with Path(__file__).with_name('global_scan.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(('d','theta','G_lower','G_upper','global_EA_upper','global_EB_upper'))
    for it in range(176,203):
        for row in check_one(F(it,2),[23],144):w.writerow(row)
