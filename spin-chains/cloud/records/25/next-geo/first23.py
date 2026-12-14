from node import *
import csv
from operator_interp import one, gap,package,operator_weights
from first_window import window
from tables import modes
c.split=cache(modes['charge'])
def test(d,j,n):
    # Check bin midpoints first where interpolation error is usually largest.
    by={}
    for k in sorted(range(n),key=lambda k:abs(k+.5-n/2)):
        by[k]=gap(one('Anew',j,d,k,n),one('Bnew',j,d,k,n));
        if by[k]<=0:return None,k,by[k]
    return min(by.values()),None,None
if __name__=='__main__':
 for j in [63,64,72,140,142,144,146,148,150]:
    z=test(23,j,32);print(j/2,[(float(v) if v is not None else None) for v in z],flush=True)
