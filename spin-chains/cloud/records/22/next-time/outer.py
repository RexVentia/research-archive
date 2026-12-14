"""Bridge the continuous estimates beyond the middle-time restart using the high-rank trajectories."""
import csv,sys
from pathlib import Path
from fractions import Fraction as F
from first_wait import node,deltas,v
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'next-distance'))
from check import radius,source
def run(last=75,extended=False):
    data=[source(i,False) for i in (2,1)]
    alltimes=sorted(data[0][2].keys()&data[1][2].keys())
    assert F(last+2) in alltimes
    radii=[{t:radius(db[t],n,s) for t in alltimes if (6 if extended else 49)<=t<=last+2} for n,s,db in data]
    with (here/('further_cells.csv' if extended else 'outer_cells.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','from','to','G_lower','G_upper'))
        for d in (range(23,25) if extended else range(19,23)):
            rows=[{t:node(db[t],d,E) for t,E in rad.items()} for (_,_,db),rad in zip(data,radii)]
            for t in alltimes:
                if t<(9 if extended else 51) or t>last:continue
                for k in range(8):
                    al,ah=deltas(rows[0],t,F(1,2),k);bl,bh=deltas(rows[1],t,F(1,4),k)
                    w.writerow((d,t+F(k,16),t+F(k+1,16),v.b.outward(al-bh,False),v.b.outward(ah-bl,True)))
if __name__=='__main__':run(75,extended='--further' in sys.argv)
