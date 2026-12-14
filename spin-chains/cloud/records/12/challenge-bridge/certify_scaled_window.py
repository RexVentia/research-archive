"""Rigorous composite Simpson integration of the d=6 diffusive window."""
import csv
from pathlib import Path
from fractions import Fraction as F
from certify_time_window import derivative_bound
here=Path(__file__).resolve().parent
def certify(path):
    with path.open() as f:
        rows=[r for r in csv.DictReader(f) if r['theta']!='equal_weight_mean']
    d=int(rows[0]['d']);T=F(5*d*d,8);L=F(d*d,8);step=F(1,4)
    values={F(r['theta']):[F(r[key]) for key in ['B_minus_A_u_lower','B_minus_A_u_upper']] for r in rows}
    n=int(L/step)
    assert n*step==L and n%2==0
    sim=[F(0),F(0)]
    for t0 in [T-L,T]:
        for k in range(n+1):
            t=t0+k*step
            w=(1-abs(t-T)/L)/L
            q=step/3*(1 if k in [0,n] else 4 if k%2 else 2)*w
            for j in range(2):
                sim[j]+=q*values[t][j]
    m3,m4=[sum(derivative_bound(p,order) for p in [F(1,2),F(1,4)]) for order in [3,4]]
    eps=step**4*(2*m4+8*m3/L)/180
    return sim[0]-eps,sim[1]+eps,eps
if __name__=='__main__':
    lo,hi,eps=certify(here/'scaled_window_samples_d6.csv')
    print(float(lo),float(hi),float(eps))
    assert lo>F(11,200)
