"""Rational interval for each selected entropy gap with a transferred radius at 100."""
import csv,sys
from fractions import Fraction as F
from pathlib import Path
import latecheck as lc
ref=list(csv.DictReader((lc.folder/'bridge.csv').open()));old=lc.start
bound={int(z['pnum']):F(z['transferred_radius']) for z in ref}
lc.start=lambda p:min(old(p),bound[p])
if __name__=='__main__':
    # Example: final_gap.py 108.5,111.5,112,115 24,25 500 final.csv 0
    ts=[F(z) for z in sys.argv[1].split(',')];ds=[int(z) for z in sys.argv[2].split(',')];k=int(sys.argv[3]);half=F(sys.argv[5]) if len(sys.argv)>5 else F(0)
    lc.output(ts,ds,k,lc.folder/sys.argv[4],half)
