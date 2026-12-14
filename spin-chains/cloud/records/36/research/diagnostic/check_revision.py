"""Verify the numbered site witnesses, energy moments, quadrature and continuous signs."""
from fractions import Fraction as F
import csv
from pathlib import Path
from simpson_error import moments, error, upper_sqrt
here=Path(__file__).resolve().parent
research=here.parent

def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def check_witness_index():
    rows=read(research/'witnesses_1_to_27.csv')
    assert [int(row['d']) for row in rows]==list(range(1,28))
    for row in rows:
        record=read(research/row['source_relative_to_research'])[int(row['source_csv_line'])-2]
        d=record.get('distance',record.get('d','27'))
        assert d==row['d']
        tkey=next(k for k in ('theta','time','left','Jt') if k in record)
        assert F(record[tkey])==F(row['theta'])
        assert F(record[row['source_column']])<=F(row['gap_upper_nat'])<0

def check_moments():
    for p in (F(1,2),F(1,4)):
        mu=moments(p)
        assert mu[2]==p*(1-p)
        # Direct two-site evaluation of the squared norm of (K-p)^2 |initial>.
        assert mu[4]==p*(1-p)*(F(5,2)-5*p+3*p*p)
    v=F(7,8);w=F(21,8)
    a,b=F(1,2),F(1,4)
    sig=[p*(1-p) for p in [a,a,b,b]]
    assert sum(sig)==v
    assert sum(moments(p)[4] for p in (a,a,b,b))+6*sum(x*y for i,x in enumerate(sig) for y in sig[i+1:])==w
    return 2*v+2*upper_sqrt(w)

def check_window():
    m=check_moments()
    rows=read(here/'pointwise26.csv')
    assert [F(z['theta']) for z in rows]==[133+F(i,24) for i in range(49)]
    for name,c,target in [('U_upper_integer',F(1,3),F('-0.0049001')),('V_upper_integer',F(1),F('-0.0443141'))]:
        bound=max(F(int(z[name]),10**6) for z in rows)+4*(1+c)*m/(8*24**2)
        assert bound<=target
    rows=read(here/'nodes26.csv'); ws=[(1 if i in (0,48) else 4 if i%2 else 2) for i in range(49)]
    quad=sum(F(w*int(z['100_40000']),144*10**6) for w,z in zip(ws,rows,strict=True))
    assert quad+error(100,40000)<F('-.03533')
    print('Checked 27 source rows, the two-site fourth moments, the full d=26 time interval and the four-copy mean.')
if __name__=='__main__':check_witness_index();check_window()
