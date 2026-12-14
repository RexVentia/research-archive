"""Read each new half-unit row once, printing certified sign changes in the new run."""
from fractions import Fraction as F
from pathlib import Path
import csv,time
from echo_witness import evalnode
base=Path(__file__).resolve().parent
def last(p):
    with (base/f'run_{p}_114_60_{58 if p==2 else 48}.csv').open() as f:
        row=list(csv.DictReader(f))[-1]
        return F(row['t'])
with (base/'signed_new.csv').open('w',newline='') as out:
    w=csv.writer(out);w.writerow(('d','theta','G_lower','G_upper','finite_EA_upper','finite_EB_upper'))
    t=F(88);seen=set()
    while t<=101:
        if min(last(1),last(2))<t:
            time.sleep(3);continue
        rows=evalnode(t,(23,24),pieces=216)
        for row in rows:
            w.writerow(row)
            if row[3]<0 and row[0] not in seen:print('FIRST',row,flush=True);seen.add(row[0])
        out.flush()
        t+=F(1,2)
    print('finished',flush=True)
