"""Certified half-line witnesses using the new symmetric-product error bound."""
import sys,csv
from fractions import Fraction as F
from functools import cache
import latecheck as lc
from split_sharp import sharp
oldenergy=lc.energy_strang
from continue_witness import refined_start
@cache
def start(p):
    q=F(p,4);row,parts=lc.errors(p,F(100),local=True)
    return parts[0]+parts[1]+sharp(114,60,F(50),q)+F(1,10**12)

def enable():
    lc.start=start;lc.energy_strang=lambda n,s,t,p,q:sharp(n,s,t,p)
if __name__=='__main__':
    enable();ds=[int(z) for z in sys.argv[2].split(',')]
    ts=sorted(set(lc.read(1))&set(lc.read(2))) if sys.argv[1]=='all' else [F(z) for z in sys.argv[1].split(',')]
    lc.output(ts,ds,int(sys.argv[3]),lc.folder/sys.argv[4],F(sys.argv[5]) if len(sys.argv)>5 else F(0))
