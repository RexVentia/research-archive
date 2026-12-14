import sys
from functools import lru_cache
from fractions import Fraction as F
from tables import load,modes,c,fine_asym
from energy import sqceil
na,nb,tst,dst,m,rad=sys.argv[1:]
t=F(tst);d=int(dst);span=F(rad)
c.split=lru_cache(maxsize=None)(modes[m])
intervals=[]
for name in (na,nb):
    n,s,data=load(name);row=data[t];p=F(row['p'])
    intervals.append(fine_asym(row,n,s,d,extra=span*sqceil(p*(1-p)),pieces=180))
l,h=intervals[0];u,v=intervals[1]
print('A,B,mode,d,midpoint,halfwidth,G_lower,G_upper')
print(','.join(map(str,(na,nb,m,d,t,span,c.outlo(l-v),c.outhi(h-u)))))
