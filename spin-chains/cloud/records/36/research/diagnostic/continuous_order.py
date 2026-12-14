"""Certify both affine entropy-kernel endpoints at every real time, using exact curvature bounds."""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import argparse, csv
from correlated_witness import witness_uv, GRID
from bloch_cells import cells_for_state
from simpson_error import moments, add_independent, upper_sqrt

def curvature():
    total=[F(1)]+[F(0)]*8
    for p in (F(1,2),F(1,4)):
        for _ in range(2):
            total=add_independent(total,moments(p))
    return 2*upper_sqrt(total[4])+2*total[2]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--d',type=int,default=26);ap.add_argument('--out',required=True)
    args=ap.parse_args(); h=F(1,24); m=curvature()
    highs=[[],[]]
    with open(args.out,'w',newline='') as fd:
        w=csv.writer(fd);w.writerow(['theta','U_upper_integer','V_upper_integer'])
        for i in range(49):
            t=133+i*h
            data=witness_uv(*[cells_for_state(p,t,args.d,F(0),48) for p in (2,1)])
            row=[int(data[j].max()) for j in (1,3)]
            for arr,val in zip(highs,row):arr.append(F(val,GRID))
            w.writerow([str(t),*row]);fd.flush()
    print('curvature per unit operator bound',float(m))
    for arr,c in zip(highs,(F(1,3),F(1))):
        err=4*(1+c)*m*h*h/8
        print('W',c,'max node',float(max(arr)),'interpolation cost',float(err),'uniform upper',float(max(arr)+err))
if __name__=='__main__':main()
