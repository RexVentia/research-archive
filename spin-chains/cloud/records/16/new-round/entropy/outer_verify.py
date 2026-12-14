"""Locate guaranteed inner and outer space-time regions with opposite entropy signs."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,factorial
import csv
from certify_fan import nodes,entropy_impurity,interpolation
from energy_moments import derivative_bound
from fast_entropy import H
from xxx_certificate import decimal_outward
here=Path(__file__).resolve().parent
def read(n):
    with (here/f'outer_{n}.csv').open() as f:
        return {(F(r['time']),int(r['d'])):tuple(F(r[k]) for k in ('mixed_lo','mixed_hi','axial2_lo','axial2_hi')) for r in csv.DictReader(f)}
def floorsqrt(x):return isqrt(x.numerator//x.denominator)
def far_bound():
    # sinh(1) < 6/5: tail starting at 1/7! has successive ratios <= 1/72.
    assert sum(F(1,factorial(k)) for k in (1,3,5))+F(72,71*factorial(7))<F(6,5)
    assert sum(F(6**k,factorial(k)) for k in range(16))>400
    return H(F(1,2))[0]-H(F(1,4))[1]-3*H(F(1,400))[1]
def run():
    tables=read(2),read(4);bounds={}
    rem=[derivative_bound(p)*F(105,4096)*F(1,2)**4/24 for p in (F(1,2),F(1,4))]
    for j in range(16):
        t0=F(12)+F(j,2)
        for d in range(3,30):
            rr=[[table[t0+x/2,d] for x in nodes] for table in tables]
            for c in range(8):
                v=[]
                for rows,err in zip(rr,rem):
                    m=interpolation([r[:2] for r in rows],c,4*err);z=interpolation([r[2:] for r in rows],c,2*err)
                    ss=entropy_impurity(m);sd=entropy_impurity((1-z[1],1-z[0]))
                    v.append((sd[0]-ss[1],sd[1]-ss[0]))
                bounds[t0+F(c,16),d]=(v[0][0]-v[1][1],v[0][1]-v[1][0])
    with (here/'interface_cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('from_theta','to_theta','site','G_lower','G_upper'))
        for (t,d),(a,b) in sorted(bounds.items()):w.writerow((t,t+F(1,16),d,decimal_outward(a),decimal_outward(b,True)))
    upper=F(1,16);times=sorted({t for t,d in bounds})
    def extrema(v1,v2):
        z=[bounds[t,d] for t in times for d in range(floorsqrt(t*v1*v1),floorsqrt((t+upper)*v2*v2)+1)]
        return min(a for a,b in z),max(b for a,b in z)
    ou=far_bound()
    items=[]
    for a,b in [(F(1),F(7,4)),(F(1),F(9,5)),(F(1),F(37,20)),(F(11,4),F(13,4)),(F(3),F(3))]:
        lo,hi=extrema(a,b)
        items.append(('floor(lambda sqrt(theta))',a,b,decimal_outward(lo),decimal_outward(hi,True)))
    for a in [F(3),F(7,2),F(4),F(9,2),F(5)]:
        s=min([ou]+[bounds[t,d][0] for t in times for d in range(floorsqrt(t*a*a),30)])
        items.append(('d>=floor(a sqrt(theta))',a,'inf',decimal_outward(s),'-'))
    items.append(('d>=30',30,'inf',decimal_outward(ou),'-'))
    for x in items:print(*x,flush=True)
    with (here/'interface_summary.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('region','a','b','G_lower','G_upper'));w.writerows(items)
if __name__=='__main__':run()
