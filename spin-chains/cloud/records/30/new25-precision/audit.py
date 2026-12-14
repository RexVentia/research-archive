"""Half-line G intervals for the direct high-rank extension from theta=100."""
from pathlib import Path
import sys,csv
from fractions import Fraction as F
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'work24'))
from sharp_gap import start,sharp,lc
ranks={2:116,1:94}
def read(p):
    with (here/f'run_{p}_114_28_{ranks[p]}.csv').open() as f:
        return {F(r['t']):r for r in csv.DictReader(f) if r.get('wall_s')}
def rad(r,t,p):
    return start(p)+F(r['range_error'])+F(r['discard_error'])+F(2,10**6)+sharp(114,28,t-100,F(p,4))
def scan():
    lc.start=start
    lc.read=read
    lc.radius=rad
    times=sorted(set(read(2))&set(read(1)))
    if len(sys.argv)>1 and sys.argv[1] != 'all':times=[F(s) for s in sys.argv[1].split(',')]
    ds=[int(v) for v in (sys.argv[2] if len(sys.argv)>2 else '25,26').split(',')]
    K=int(sys.argv[3]) if len(sys.argv)>3 else 120
    file=sys.argv[4] if len(sys.argv)>4 else 'results.csv'
    half=F(sys.argv[5]) if len(sys.argv)>5 else F(0)
    lc.output(times,ds,K,here/file,half)
if __name__=='__main__':scan()
