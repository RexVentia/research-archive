"""Merge independent cell certificates by the strongest lower bound per small cell."""
from fractions import Fraction as F
from pathlib import Path
import csv
folder=Path(__file__).resolve().parent;root=folder.parents[1]
files=[root/'next-certs'/'next-shell'/'tight_tube.csv',*sorted(folder.glob('enhanced_*.csv'))]
records={}
for f in files:
    with f.open() as fh:
        for r in csv.DictReader(fh):
            l,h=F(r['left']),F(r['right']);z=F(r.get('m_lower',r.get('m_lo')));assert 32*l==(32*l).__floor__() and 32*h==(32*h).__floor__()
            for j in range(int(l*32),int(h*32)):
                if j not in records or z>records[j][0]:records[j]=(z,f.stem)
start=int(F(247,16)*32);end=start;minimum=F(1)
with (folder/'continuous.csv').open('w') as fh:
    w=csv.writer(fh);w.writerow(['left','right','m_lower','trajectory'])
    while end in records and records[end][0]>0:
        lo,source=records[end];w.writerow([F(end,32),F(end+1,32),float(lo),source]);minimum=min(minimum,lo);end+=1
print('continuous',F(start,32),F(end,32),'min',float(minimum))
for t in (20,40,50,60,70,80,90,100):
    if end>t*32:
        v,j=min((records[j][0],j) for j in range(t*32,end));print('from',t,'minimum',float(v),'at',F(j,32))
