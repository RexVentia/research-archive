"""Join original and refined continuous-time enclosures and the infinite-tail bound."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import csv
from outer_verify import far_bound,decimal_outward
here=Path(__file__).resolve().parent
def read(name):
    rows=defaultdict(list)
    with (here/name).open() as f:
        for r in csv.DictReader(f):
            d=int(r['site']);a,b,z=map(F,(r['from_theta'],r['to_theta'],r['G_lower']))
            assert 12<=a<b<=20
            rows[d].append((a,b,z))
    return rows
def main():
    rows=read('interface_cells.csv');rows.update(read('refined_cells.csv'))
    minima={}
    for d in range(10,30):
        cells=sorted(rows[d]);assert cells[0][0]==12 and cells[-1][1]==20
        assert all(r[1]==s[0] for r,s in zip(cells,cells[1:]))
        minima[d]=min(x[2] for x in cells)
        assert minima[d]>0
    minima['>=30']=far_bound()
    lowest=min(minima.values());assert lowest>=F('0.00181466')
    with (here/'outer_positive.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('site','G_lower_on_12_to_20'))
        for d,z in minima.items():w.writerow((d,decimal_outward(z)))
    print('all d>=10, all real theta in [12,20]:',decimal_outward(lowest))
if __name__=='__main__':main()
