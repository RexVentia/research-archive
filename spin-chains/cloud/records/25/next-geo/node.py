from fractions import Fraction as F
from functools import cache
from echo import *
from tables import load, c, fine_asym
from decide import entropy,D
from energy import sqceil
@cache
def delta(n,d,t,p):
    # One hand-verified split suffices for all sites through d=27, t<=88.125.
    s=min(t,F(67));return echo(n,27,t,s,p)
@cache
def fannes(x):
    k=(x*D).__ceil__();assert k<D//2;return entropy(k)[1]

def node(d,t,q,pieces):
    t,q=F(t),F(q);out=[]
    for nm in ['Anew','Bnew']:
        n,s,db=load(nm);row=db[t];p=F(row['p']);r=delta(n,d,t+q,p)
        # fine_asym includes global finite-chain tail. Subtract it explicitly, retaining the finite N MPS errors.
        e=q*sqceil(p*(1-p))-c.qround(c.tail(n,t,p));lo,hi=fine_asym(row,n,s,d,extra=e,pieces=pieces)
        shift=2*fannes(r);out.append((lo-shift,hi+shift))
    a,b=out;return c.outlo(a[0]-b[1]),c.outhi(a[1]-b[0])
if __name__=='__main__':
    for t in [84,84.5,85,85.5,86,86.5,87,87.5,88]:
        for d in (20,21,22,23):
            print(t,d,*node(d,t,0,192),flush=True)
