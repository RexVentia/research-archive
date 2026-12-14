"""Propagate replayed integer sector moments to conditional-environment overlaps."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
if len(sys.argv) > 1:
    base = Path(sys.argv[1])
else:
    base = here.parents[1] / 'old-cert/challenge-distance'
sys.path.insert(0, str(base))
from verify import read
from xxx_certificate import sqrt_bounds, decimal_outward as fmt, increasing_entropy


def exact_parameters(rows, p):
    weights = 4*p*(1-p)
    errors = {int(row["error_grid"]) for row in rows}
    assert len(errors) == 1
    error = Q(errors.pop(), 2**46)
    assert sorted(int(r['n']) for r in rows) == list(range(len(rows)))
    mass, occ, re, im = [sum(weights**int(r["n"])*int(r[k]) for r in rows)
                         for k in ('mass', 'occ', 'wr', 'wi')]
    assert mass > 0
    occ,re,im = [v/mass for v in (occ,re,im)]
    pop = p + (1-2*p)*occ + weights*re
    r2 = (1-2*occ)**2 + 4*weights*(re*re+im*im)
    assert 0<=r2<=1 and 0<=pop<=1
    # Hermitian trace distance <= error and its stronger purified-distance bound.
    # Contractivity constrains both (abs(r_z),sqrt(1-r.r)) coordinates within 2 error.
    a = abs(1-2*pop)
    clo,chi = sqrt_bounds(1-r2)
    al,ah = max(Q(0),a-2*error),min(Q(1),a+2*error)
    cl,ch = max(Q(0),clo-2*error),min(Q(1),chi+2*error)
    assert ah < 1
    t2_lo,t2_hi = cl*cl/(1-al*al), min(Q(1),ch*ch/(1-ah*ah))
    entropy = increasing_entropy((1-ah)/2,(1-al)/2)
    return t2_lo,t2_hi,*entropy


def main():
    a, b = [read(base/f'train_p{i}.csv') for i in (4,2)]
    records = []
    for s,d in sorted(a.keys() & b.keys()):
        alo,ahi,sal,sah = exact_parameters(a[s,d],Q(1,2))
        blo,bhi,sbl,sbh = exact_parameters(b[s,d],Q(1,4))
        row = [str(Q(s,4)),d]
        for lo,hi in ((alo,ahi),(blo,bhi),(alo-bhi,ahi-blo),(sal-sbh,sah-sbl)):
            row+= [fmt(lo),fmt(hi,True)]
        records.append(row)
    with (here/'certified_environment.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['theta','d','T_A2_lo','T_A2_hi','T_B2_lo','T_B2_hi','contrast_lo','contrast_hi','J_lo','J_hi'])
        w.writerows(records)
    for r in records:
        print(*r)


if __name__=='__main__':
    main()
