"""Use a separately proved local finite-volume echo bound at N114,d<=24,t<=101."""
import sys
from pathlib import Path
from fractions import Fraction as F
from continue_witness import errors, fine
from decide import entropy, ceilD
from gram import root
def bounds(p,t,d,pieces):
    row,parts=errors(p,t,True)
    E=sum(parts)+F(1,10**12)  # appended product, harmless additional margin
    fine.radius=lambda row,n,s:E
    lo,hi=fine.asym(row,114,60,d,pieces=pieces)
    return lo,hi,E
def evalnode(t,ds,pieces=160):
    assert t<=101 and max(ds)<=24
    delta=F(1,10**11)
    # δ upper 9.146e−12 at N114,t≤101,d≤24. Both dephasing and identity are trace contractions.
    wid=4*entropy(ceilD(delta))[1]
    out=[]
    for d in ds:
        al,ah,ea=bounds(2,t,d,pieces);bl,bh,eb=bounds(1,t,d,pieces)
        lo,hi=al-bh-wid,ah-bl+wid
        out.append((d,str(t),float(F((lo*10**8).__floor__(),10**8)),float(F((hi*10**8).__ceil__(),10**8)),float(F((ea*10**8).__ceil__(),10**8)),float(F((eb*10**8).__ceil__(),10**8))))
    return out
if __name__=='__main__':
    for t in map(F,sys.argv[1:]):
        for row in evalnode(t,(23,24)):print(*row,sep=',',flush=True)
