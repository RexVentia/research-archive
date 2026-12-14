"""Check exact time grids and cumulative budgets of each local source table."""
import csv
from fractions import Fraction
from pathlib import Path
from windows import OUT


if __name__ == '__main__':
    base=Path(__file__).resolve().parent/'refined'
    with (OUT/'record_ends.csv').open('w') as out:
        writer=csv.writer(out)
        writer.writerow(['record','first','last','nodes','step'])
        for path in sorted(base.glob('*.csv')):
            with path.open() as stream:
                rows=list(csv.DictReader(stream))
            assert rows and all(r['wall_s'] for r in rows)
            ts=[Fraction(r['t']) for r in rows]
            step=ts[1]-ts[0]
            assert abs(step) in (Fraction(1,4),Fraction(1,24))
            assert all(t-s==step for s,t in zip(ts,ts[1:]))
            for key in ('range_error','discard_error','wall_s'):
                assert all(Fraction(r[key])>=Fraction(l[key]) for l,r in zip(rows,rows[1:]))
            writer.writerow([path.name,str(ts[0]),str(ts[-1]),len(ts),str(step)])
