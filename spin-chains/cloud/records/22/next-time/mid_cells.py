"""Restart the original 72-site sweep from its saved time-32 tensor center."""
from fractions import Fraction as F
from pathlib import Path
import csv
from early import energy_strang,qround,tail
from first_wait import node,deltas,v
here=Path(__file__).resolve().parent
def read(p):
    data=v.load(p);start=data[F(32)]
    Eprev=sum(F(start[k]) for k in ('range_error','discard_error'))+F(2,10**6)
    def put(row,cont):
        t=F(row['t'])
        E=(sum(F(row[k]) for k in ('range_error','discard_error'))+(Eprev if cont else 0)+F(2,10**6)
           +qround(energy_strang(72,144,t,F(p,4)))+qround(tail(72,t,F(p,4))))
        return t,(row,E)
    with (here/f'mid_{p}_72_144_36.csv').open() as f:
        out=dict(put(row,True) for row in csv.DictReader(f))
    out.update([put(start,False)])
    return out
def main():
    inputs=[read(p) for p in (2,1)]
    assert all(F(52) in db for db in inputs)
    with (here/'mid_cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','from','to','G_lower','G_upper'))
        for d in range(15,23):
            rows=[{t:node(row,d,E) for t,(row,E) in db.items()} for db in inputs]
            for k in range(32*8+1,52*8-1):
                t=F(k,8)
                for h in range(2):
                    vals=[]
                    for sub in range(4*h,4*h+4):
                        aa,ab=deltas(rows[0],t,F(1,2),sub,F(1,8),(4,))
                        ba,bb=deltas(rows[1],t,F(1,4),sub,F(1,8),(4,))
                        vals.append((aa-bb,ab-ba))
                    w.writerow((d,t+F(h,16),t+F(h+1,16),v.b.outward(min(l for l,u in vals),False),v.b.outward(max(u for l,u in vals),True)))
if __name__=='__main__':main()
