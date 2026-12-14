"""Compute each high-rank half-time node with a reproducible, fixed entropy enclosure."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path
import csv,sys
from tables import scan
ROOT=Path(__file__).parent
def one(job):
    d,lo,hi,mode=job
    return list(scan('Anew','Bnew',lo,hi,d,d,mode,72))
if __name__=='__main__':
    lo,hi=map(F,sys.argv[1:3]);mode=sys.argv[3]
    path=ROOT/f'nodes_{mode}_{int(2*lo)}_{int(2*hi)}.csv'
    with path.open('w') as f,ProcessPoolExecutor(max_workers=4) as pool:
        w=csv.writer(f)
        w.writerow(['A','B','split','d','theta','G_lower','G_upper','E_A_upper','E_B_upper'])
        for rows in pool.map(one,[(d,lo,hi,mode) for d in range(20,28)]):
            w.writerows(rows);f.flush()
