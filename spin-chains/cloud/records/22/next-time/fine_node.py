from fractions import Fraction as F
from pathlib import Path
import sys,csv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'next-distance'))
from tables import scan
q=F(165,2)
with (here/'fine_nodes.csv').open('w') as f:
    w=csv.writer(f);w.writerow('A B split d theta G_lower G_upper E_A_upper E_B_upper pieces'.split())
    for n in (800,4800,12000):
        row=next(iter(scan('Anew','Bnew',q,q,22,22,'charge',n)))
        w.writerow(row+[n]);f.flush()
        if row[6]<0:break
