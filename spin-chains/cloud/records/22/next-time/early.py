"""Propagate certified short-grid observations over the weak oscillatory precursor."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys
from first_wait import node,deltas,v
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'next-distance'))
from check import tail,qround
from energy import energy_strang
def read(p):
    path=here/f'run_{p}_54_72_22.csv'
    out={}
    for row in csv.DictReader(path.open()):
        t=F(row['t'])
        E=F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+qround(energy_strang(54,72,t,F(p,4)))+qround(tail(54,t,F(p,4)))
        out[t]=(row,E)
    return out
def main():
    inputs=[read(p) for p in (2,1)]
    assert all(F(33) in db for db in inputs)
    with (here/'early_cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','from','to','G_lower','G_upper'))
        for d in range(15,23):
            rows=[{t:node(row,d,E) for t,(row,E) in db.items() if t>=13} for db in inputs]
            for k in range(14*8,32*8):
                t=F(k,8)
                for h in range(2):
                    vals=[]
                    for sub in range(4*h,4*h+4):
                        aa,ab=deltas(rows[0],t,F(1,2),sub,F(1,8),(4,))
                        ba,bb=deltas(rows[1],t,F(1,4),sub,F(1,8),(4,))
                        vals.append((aa-bb,ab-ba))
                    w.writerow((d,t+F(h,16),t+F(h+1,16),v.b.outward(min(l for l,u in vals),False),v.b.outward(max(u for l,u in vals),True)))
if __name__=='__main__':main()
