"""Conservative certificate for every 2*pi time window of the half-line field quench.
The empty rotated configuration is exactly the tilted initial state.
"""
from fractions import Fraction as F
from pathlib import Path
import csv
import numpy as np
import sharp_kernel as k

def run(p, cutoff=34):
    all_items=k.configurations(cutoff+1,True)
    inside,ext,mr,shell=k.graph(all_items,p,cutoff,True)
    n=inside.shape[0]
    kept=all_items[:n]
    assert kept[0]==(0,0)
    hnorm=2*max(c.bit_count() for c,_ in kept)+1
    state=(np.zeros(n,dtype=np.int64),np.zeros(n,dtype=np.int64))
    state[0][0]=k.GRID
    err=F(0)
    for _ in range(25):
        state,inc=k.timestep(state,inside,ext,mr,shell,hnorm)
        err+=inc
    re=F(int(state[0][0]),k.GRID); im=F(int(state[1][0]),k.GRID)
    # 25/4 < 2*pi < 44/7. |L(t)-L(s)| <= p |t-s| by spectral positivity.
    eps=err+p*(F(44,7)-F(25,4))
    # Bound the components separately. Use upper bound on period (44/7)^2.
    low_re=max(F(0),abs(1-re)-eps)
    low_im=max(F(0),abs(im)-eps)
    minimum=(low_re**2+low_im**2)/((1+p)*F(44,7)**2)
    return [str(p),cutoff,n,k.decimal_outward(err,True,10),k.decimal_outward(re-eps),k.decimal_outward(re+eps,True),k.decimal_outward(im-eps),k.decimal_outward(im+eps,True),k.decimal_outward(minimum)]
if __name__=='__main__':
    with Path(__file__).with_name('period_bounds.csv').open('w') as f:
        w=csv.writer(f); w.writerow('p cutoff dimension error_at_25over4 re_lo re_hi im_lo im_hi mean_exchange_lo'.split())
        for p in (F(1,2),F(1,4)):
            row=run(p); w.writerow(row); print(*row)
