"""Jointly enclose the signed polynomial in the original four-copy test.
Positive weights are Voronoi volumes or composite Simpson weights, normalized to one.
Corner enumeration is exact on a directed integer grid. Usual shell entry is described in README.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import csv
import numpy as np
from bloch_cells import cells_for_state

GRID = 10**6

def lower(x):
    return (GRID*x.numerator)//x.denominator

def upper(x):
    return -lower(-x)

def vertices(cells):
    pairs = {(v,z) for cell in cells
             for v in (lower(cell[0][0]), upper(cell[0][1]))
             for z in (lower(cell[4][0]), upper(cell[4][1]))}
    values = np.array(sorted(pairs), dtype=np.int64)
    assert np.all((values>=0)&(values<=GRID))
    return values[:,0],values[:,1]

def witness_uv(a,b):
    ua,sa=vertices(a); ub,sb=vertices(b)
    delta=(ua[:,None]-ub[None,:])*GRID
    cross=ua[:,None]*sb[None,:]-ub[None,:]*sa[:,None]
    un=3*delta-cross; vn=delta-cross
    # Rescale W to a grid of 10^-6 with directed rounding.
    return (un//(3*GRID),-((-un)//(3*GRID)),vn//GRID,-((-vn)//GRID))

def upper_polynomial(w, k, margin):
    # beta = k / 100, margin = a * GRID. First linear term and
    # absolute difference are rounded upwards before squaring.
    ul,uh,vl,vh=w
    lin=-((-(100*uh+k*vh))//100)
    absolute=-((-np.maximum(100*uh-k*vl,k*vh-100*ul))//100)
    return int(np.max(lin-((-absolute**2)//(2*margin))))+((margin+1)//2)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--d',type=int,default=26)
    parser.add_argument('--pieces',type=int,default=48)
    parser.add_argument('--mode',choices=['cells','nodes'],default='cells')
    parser.add_argument('--parameters', default='85/35000,90/40000,95/40000,100/40000,90/50000,95/50000,100/50000,100/60000')
    parser.add_argument('--out',required=True)
    args=parser.parse_args()
    params=[tuple(map(int,z.split('/'))) for z in args.parameters.split(',')]
    assert all(0<k<=200 and 0<margin<=GRID for k,margin in params)
    half=F(1,48) if args.mode=='cells' else F(0)
    with open(args.out,'w',newline='') as fd:
        wr=csv.writer(fd);wr.writerow(['theta']+[f'{k}_{m}' for k,m in params])
        totals=[F(0)]*len(params)
        for i in range(49):
            t=133+F(i,24)
            caps=[cells_for_state(p,t,args.d,half,args.pieces) for p in (2,1)]
            w=witness_uv(*caps)
            vals=[upper_polynomial(w,k,m) for k,m in params]
            weight=(F(1 if i in (0,48) else 2,96) if half else F(1 if i in (0,48) else (4 if i%2 else 2),144))
            totals=[s+weight*v/GRID for s,v in zip(totals,vals)]
            wr.writerow([str(t),*vals]);fd.flush()
    for p,s in zip(params,totals): print(p,str(s),float(s))
if __name__=='__main__':main()
