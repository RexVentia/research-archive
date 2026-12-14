"""Rigorous opposite signs of the true entropy difference bracketing three zeros."""
from fractions import Fraction as F
from pathlib import Path
import csv
from outer_verify import read,entropy_impurity,decimal_outward
here=Path(__file__).resolve().parent
def run():
    tabs=[read(n) for n in (2,4)];rows=[]
    for top,direction in ((251,1),(253,-1),(267,-1),(271,1),(291,1),(295,-1)):
        t=F(top,16);v=[]
        for table in tabs:
            ml,mh,zl,zh=table[t,9]
            sr=entropy_impurity((ml,mh));sd=entropy_impurity((1-zh,1-zl))
            v.append((sd[0]-sr[1],sd[1]-sr[0]))
        lo,hi=v[0][0]-v[1][1],v[0][1]-v[1][0]
        assert (lo>0 if direction==1 else hi<0)
        rows.append((9,t,decimal_outward(lo),decimal_outward(hi,True)))
    with (here/'recross.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','theta','G_lower','G_upper'));w.writerows(rows)
    for r in rows:print(*r)
if __name__=='__main__':run()
