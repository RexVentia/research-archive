"""Extend the certified W table to sites 30--33 over the part of time used here."""
import sys,csv
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'严格比较'))
from archive import revised
from ledger import local,volume,table,decimal,trace

def main():
    streams={p:table(114,p,F(150)) for p in (1,2)}
    with (HERE/'extra.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['d','t','W_lower'])
        for j in range(270,301):
            t=F(j,2)
            for d in range(5,30):
                value=F(-1)
                for p in (1,2):
                    row,e,_=streams[p][t]
                    value+=local(row,p,d,e,trace(114,p,d,t))
                w.writerow([d,t,decimal(value)])
        f.flush()
        for j in range(230,291):
            t=F(j,2)
            for d in range(30,34):
                spans=(12,)*(35-d)+(11,)*(d-28)
                assert sum(spans)==112-d
                value=F(-1)
                for p in (1,2):
                    if t<=135:
                        n,row,e=revised(p,t)
                        assert n==114
                    else:
                        row,e,_=streams[p][t]
                    value+=local(row,p,d,e,volume(t,p,d,114,spans))
                w.writerow([d,t,decimal(value)])
            f.flush()
            if t%5==0:print(t,flush=True)

if __name__=='__main__':main()
