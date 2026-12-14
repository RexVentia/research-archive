"""Check for true G<0 and simultaneously true m<0, not merely inconclusive m lower."""
import csv,sys
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'next-distance'))
from check import source,radius,outhi
from fine import asym
import bell_sites as bell
dbA=source(2,False);dbB=source(1,False)
def data(r,s):
    return {F(i['theta']):i for i in csv.DictReader(r.open()) if int(i['d'])==s and F(i['G_upper'])<0}
def collect():
    paths=sorted((root/'next-distance').glob('nodes_charge*.csv'))
    rows=[]
    for d in range(20,28):
        for path in paths:
            for t,cert in data(path,d).items():
                na,sa,aa=dbA;nb,sb,bb=dbB;a=aa[t];b=bb[t]
                ea=radius(a,na,sa);eb=radius(b,nb,sb)
                bell.c.radius=lambda row,n,s:ea if row is a else eb
                ml,mh=bell.bounds(a,b,d,na,sa,F(0))
                rows.append((d,t,float(cert['G_upper']),outhi(mh),float(ml)))
    rows.sort(key=lambda r:r[3]);print(rows[:12]);return rows
if __name__=='__main__':collect()
