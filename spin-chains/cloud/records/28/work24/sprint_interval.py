"""Interval certification of G24 through a qubit Hessian and the energy moments."""
from fractions import Fraction as F
from math import comb
import csv,sys
from pathlib import Path
from sprint_sharp import s,enable
from bell_sites import mixed_coord
from decide import sqrtb,ceilD,entropy,logb,D
from spectral import mu_two_copy
import sympy as sp

def M2(p):
    two=mu_two_copy(p,2);one=[F(1)]
    for k in range(1,5):one.append((two[k]-sum(comb(k,j)*one[j]*one[k-j] for j in range(1,k)))/2)
    B=sp.Matrix([[(-1)**i*comb(2,i)*one[2-i+j] for j in range(3)] for i in range(3)])
    roots=B.charpoly().as_poly().intervals(eps=sp.Rational(1,10**10))
    return sum(m*max(abs(F(a)),abs(F(b))) for (a,b),m in roots)

def atanh_up(r):
    # atanh r = -(1/2) log((1-r)/(1+r)).
    q=(1-r)/(1+r);lo,hi=logb((q*D).__floor__());return F(-lo,2*D)

def main():
    enable();M={p:M2(F(p,4)) for p in (1,2)}
    rr={p:s.read(p) for p in (1,2)};rows={F(r['theta']):F(r['G_upper']) for r in csv.DictReader((s.lc.folder/'sprint_scan_sharp.csv').open()) if r['d']=='24'}
    with (s.lc.folder/'sprint_cells.csv').open('w') as fh:
        w=csv.writer(fh);w.writerow(['left','right','rA_upper','rB_upper','minus_G2_upper','G_upper'])
        for t in sorted(rows):
            h=F(1,10);u=t+h
            if u not in rows:continue
            cap={}
            for p in (2,1):
                c=min(mixed_coord(rr[p][z],24,s.radius(rr[p][z],z,p)+h/4)[0] for z in (t,u));cap[p]=min(F(1),sqrtb(1-c*c)[1]);assert cap[p]<1
            fA=atanh_up(cap[2]);fB=atanh_up(cap[1]);K=M[2]*fA+M[1]*fB+F(3,4)*fB/cap[1]
            # The saved pointwise bounds already include a nonnegative half-line tail and hence cover the finite chain too.
            # Add a uniform volume allowance when passing from the interpolated finite chain to the half line.
            vol=4*entropy(ceilD(s.lc.localcut(u,24)))[1]
            g=max(rows[t],rows[u])+K*h*h/8+vol
            w.writerow([t,u,*[s.lc.outward(q,True) for q in (cap[2],cap[1],K,g)]])
if __name__=='__main__':main()
