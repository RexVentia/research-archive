"""Sufficient local accuracy at t=180, conditional on proximity to the product-run centres."""
import csv,sys
from fractions import Fraction as F
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第二轮/回波'))
from volume import volume,WORK
sys.path.insert(0,str(WORK/'continuation'))
import prefix
from decide import ceilD,entropy
from spherical28 import bound

def up(x):
    return prefix.decimal(prefix.up(x))

def run():
    with (HERE/'readings.csv').open() as f:
        rows={int(r['d']):r for r in csv.DictReader(f) if r['run']=='D48s8' and r['t']=='180'}
    with (HERE/'tolerances.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('d A_trace B_trace entropy_padding G_upper_at_A060_B030 A_sufficient B_sufficient G_upper_at_sufficient'.split())
        for d in range(29,36):
            row=rows[d]
            spans=(12,)*(39-d)+(11,)*(d-29)
            assert sum(spans)==149-d
            v=[volume(180,p,d,151,spans) for p in (2,1)]
            assert all(0<x<F(1,2) for x in v)
            pad=sum(2*entropy(ceilD(x))[1] for x in v)
            centre=[{f'y{d}':row['y'+s],f'u{d}':row['u'+s]} for s in ('A','B')]
            def upper(m):
                return (bound(centre[0],F(m,1000),True,d,45)-
                        bound(centre[1],F(m,2000),False,d,45)+pad)
            lo,hi=1,100
            assert upper(lo)<0
            while hi-lo>1:
                mid=(lo+hi)//2
                if upper(mid)<0:lo=mid
                else:hi=mid
            val=upper(lo)
            assert val<0
            data=[d,*map(up,v),up(pad),up(upper(60)),lo/1000,lo/2000,up(val)]
            w.writerow(data);f.flush();print(data,flush=True)
if __name__=='__main__':
    run()
