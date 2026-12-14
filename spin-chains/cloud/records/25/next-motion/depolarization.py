"""Recompute transverse margin and common-depolarization ordering from Arrival_and_Order sources.
Usage: python depolarization.py ../next-certs [--scan]
"""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('archive', type=Path)
parser.add_argument('--scan', action='store_true')
opts=parser.parse_args()
root=opts.archive.resolve()
sys.path[:0]=[str(root/'next-distance'), str(root/'shortpaper-d15')]
import decide
import fine
D=10**8

def lower(x): return f'{(x*D).__floor__()/D:.8f}'
def upper(x): return f'{(x*D).__ceil__()/D:.8f}'

def data(path):
    with path.open() as stream: return list(csv.DictReader(stream))

def read(d,t):
    paths=sorted((root/'next-distance').glob('nodes_charge*.csv'))
    old=next(r for p in paths for r in data(p) if int(r['d'])==d and F(r['theta'])==t and (r['A'],r['B'])==('Anew','Bnew'))
    rows=[]
    for k,p in [('A',2),('B',1)]:
        path=next((root/'next-distance').glob(f'run_{p}_102_86_*.csv'))
        row=next(r for r in data(path) if F(r['t'])==t)
        row['E']=F(old[f'E_{k}_upper'])
        rows.append(row)
    return old,*rows

def transverse(row,d):
    # Chord radius 2E on (|r_z|, |r_perp|, sqrt(1-|r|^2)) unit sphere.
    # The previously certified CSV caps carry 2e-6 additional component slack.
    v=2*F(row[f'u{d}'])
    eps=F(2,10**6); e=row['E']
    l=max(F(0),v-eps);h=min(F(1),v+eps)
    c=1-2*e*e
    lo=max(0,l*c-2*e*decide.sqrtb(1-l*l)[1])
    hi=1 if h>=c else min(1,h*c+2*e*decide.sqrtb(1-h*h)[1])
    return lo,hi

def noisy_bounds(a,b,d,retention,pieces=180):
    # Matched angular, population and purity bounds from the existing rational checker.
    # Entropy of a Bloch vector of length retention*s is phi(retention*s).
    @lru_cache(maxsize=None)
    def face(z,c):
        rl,rh=decide.sqrtb(1-c*c)
        yl,yh=decide.phi(retention*z)
        return yl-decide.phi(retention*min(rl,F(1)))[1], yh-decide.phi(retention*min(rh,F(1)))[0]
    fine.face=face
    fine.radius=lambda row,n,s: row['E']
    al,au=fine.asym(a,102,86,d,pieces=pieces)
    bl,bu=fine.asym(b,102,86,d,pieces=pieces)
    return al-bu,au-bl

if __name__=='__main__':
    for d,t in [(20,67),(20,87),(21,85)]:
        old,a,b=read(d,F(t))
        al,ah=transverse(a,d); bl,bh=transverse(b,d)
        print(f'd={d}, theta={t}, archived G upper {old["G_upper"]}, bA-bB [{lower(al-bh)},{upper(ah-bl)}], U_A-U_B [{lower(al**2-bh**2)},{upper(ah**2-bl**2)}]')
        if not opts.scan or (d,t)!=(20,67): continue
        for l in ('0.50','0.65','0.70','0.75','0.80','0.85','0.90','0.95','0.97','0.98','0.99','0.995','1'):
            lo,hi=noisy_bounds(a,b,d,F(l))
            print(f'  lambda={l} G=[{lower(lo)},{upper(hi)}]')
