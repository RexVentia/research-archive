"""114-site continuation from the archived high-rank pair at time 135."""
import csv
import importlib.util
import sys
import time

from source import HERE,WORK,F
from high28 import step
from improve50 import single_thread
from watch28 import anchor_path


def run(p):
    single_thread()
    import numpy as np
    rank={1:40,2:48}[p]
    path=WORK/'large/work/refined/evolve.py'
    sys.argv=[str(path),str(p),'114','10',str(rank),'100','135']
    spec=importlib.util.spec_from_file_location('engine',path)
    e=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(e)
    with np.load(anchor_path(p,135)) as z:
        assert int(z['bookkeeping'][0])==135*32
        e.a=[z[f'site_{j}'] for j in range(114)]
    inc=disc=0
    start=time.monotonic()
    with (HERE/f'short_{p}.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['t','range_error','discard_error',*[f'{b}{j}' for j in range(39) for b in 'yu']])
        for i in range(191):
            if i:
                inc,disc=step(e,inc,disc)
            if i%5: continue
            t=135+F(i,10)
            writer.writerow([t,F(inc,10**13),F(disc,10**13),*e.read_profile()])
            f.flush()
            if i%20==0:
                print(p,t,inc/10**13,disc/10**13,time.monotonic()-start,flush=True)


if __name__=='__main__':
    ps=list(map(int,sys.argv[1:])) or [1,2]
    for p in ps: run(p)
