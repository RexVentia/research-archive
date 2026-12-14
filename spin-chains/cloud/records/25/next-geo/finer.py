from node import F,c
from functools import cache
from pathlib import Path
import sys,csv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'next-time'))
import first_wait as fw
from tables import load,modes
from derivative import derivative
c.split=cache(modes['charge'])
# The exact m-th derivatives are the trace-norm bounds derived independently in derivative.py.
fw.dd=lambda order,p,kind:derivative(p,order,1+(kind=='D'))
@cache
def db(nm,d):
    n,s,data=load(nm);return {t:fw.node(v,d,c.radius(v,n,s)) for t,v in data.items()}
def check(d,t,k):
    aa,ab=fw.deltas(db('Anew',d),t,F(1,2),k,orders=(4,6,8,10));ba,bb=fw.deltas(db('Bnew',d),t,F(1,4),k,orders=(4,6,8,10));return aa-bb,ab-ba
if __name__=='__main__':
 for t in [F(63,2),F(32),F(64),F(70),F(86)]:
    print('t',t,[(c.outlo(l),c.outhi(h)) for l,h in (check(23,t,k) for k in range(8))],flush=True)
