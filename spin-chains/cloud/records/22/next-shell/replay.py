"""Replay L from compact one/two-site records with rational arithmetic, no tensor archive needed."""
import csv,sys
from fractions import Fraction as F
import verify as v
import covariance as cv
import verify_refined as r
def compact(t,p,ds,E,s=None,rank=None):
    with (v.HERE/f'cov_{p}_{s}_{rank}_{t}.csv').open() as f:
        tab=list(csv.DictReader(f))
    q={int(z['site_i']):tuple(F(z[k]) for k in ('q_x_i','q_y_i','q_z_i')) for z in tab}
    assert sorted(q)==list(ds)
    values={tuple(sorted((int(z['site_i']),int(z['site_j'])))):F(z['O_i_O_j_center']) for z in tab}
    q2=[sum(y*y for y in q[d]) for d in ds]
    C=[[values[tuple(sorted((a,b)))]-q2[i]*q2[j] for j,b in enumerate(ds)] for i,a in enumerate(ds)]
    return cv.enclosure(q2,C,E)
if __name__=='__main__':
    cv.build=compact
    for fine in [False,True]:
        if (v.HERE/f'cov_2_{192 if fine else 144}_{48 if fine else 36}_50.csv').exists():r.main(fine)
