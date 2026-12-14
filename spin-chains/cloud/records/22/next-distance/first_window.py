"""Rigorous interpolation with the auxiliary two-copy singlet amplitude."""
import csv
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from tables import load,modes,c
from energy import sqceil
from decide import sqrtb,phi
c.split=lru_cache(maxsize=None)(modes['energy'])
def initial(p):
    return p,p,F(0)
def endpoints(name,t,d):
    n,s,rr=load(name);p=F(1,2) if name.startswith('A') else F(1,4)
    if t==0:return initial(p)
    r=rr[t];E=c.radius(r,n,s)
    y=F(r[f'y{d}']);u=F(r[f'u{d}']);pad=F(1,10**6)
    aa=max(F(0),abs(1-2*y)-2*pad);bb=max(F(0),2*u-2*pad)
    amp=sqrtb(max(F(0),1-aa**2-bb**2))[1]/2+E
    return max(F(0),y-E-pad),min(F(1),y+E+pad),amp
def numbers(p):
    var=p*(1-p)
    # Exact fourth moments can also be checked using the product vectors in derivative.py.
    fourth={F(1,2):F(3,16),F(1,4):F(69,256)}[p]
    return sqceil(fourth)+var,sqceil(2*fourth+6*var**2)
def window(d,t0,t1,an='Anew',bn='Bnew'):
    st=(t1-t0)**2/8
    ay0,ay1,c0=endpoints(an,t0,d);by0,by1,_=endpoints(bn,t0,d)
    az0,az1,c1=endpoints(an,t1,d);bz0,bz1,_=endpoints(bn,t1,d)
    my,mc=numbers(F(1,2));ny,_=numbers(F(1,4))
    l=max(F(0),min(ay0,az0)-st*my);h=min(F(1),max(ay1,az1)+st*my)
    m=max(abs(1-2*l),abs(1-2*h)); entropyA=phi(m)[0]
    l=max(F(0),min(by0,bz0)-st*ny);h=min(F(1),max(by1,bz1)+st*ny)
    m=max(F(0),1-2*h,2*l-1);entropyB=phi(m)[1]
    amp=min(F(1,2),max(c0,c1)+st*mc)
    mixedA=phi(sqrtb(1-4*amp**2)[0])[1]
    return entropyA-entropyB-mixedA
if __name__=='__main__':
    from sys import argv
    d=int(argv[1]);end=F(argv[2]);count=int(2*end);v=[]
    for j in range(count):
        l=F(j,2);r=l+F(1,2)
        b=window(d,l,r)
        v.append(b)
        if b<=0:break
    if v[-1]<=0:print('positive through',l,'min certified before',c.outlo(min(v[:-1])),'first failed cell',float(v[-1]))
    else:print('positive through',end,'minimum',c.outlo(min(v)))
