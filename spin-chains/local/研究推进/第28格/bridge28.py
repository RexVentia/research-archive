"""Fill the gap between positive-order quarter nodes by a short replay from 104."""
import argparse
import csv
import importlib.util
import os
import shutil
import sys
import time
from fractions import Fraction as F
from functools import cache

from certify_high28 import advance_radius
from forward28 import HERE, WORK
from high28 import STEPS, step
from watch28 import anchor_path, rows, tensor_time

START = 104
SUBSTEPS = 24
RANK = {2: 86, 1: 72}


def evolve(p, end):
    os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    import numpy as np
    current = WORK.parent / f'high28_state_{p}.npz'
    saved = anchor_path(p,START)
    while not saved.exists():
        if (current.exists() and START in rows(p) and
                time.time() - (HERE / f'high28_{p}.csv').stat().st_mtime > 8):
            actual = tensor_time(current)
            if actual > START:
                raise ValueError('Rebuild the 104 checkpoint with high28.py')
            if actual == START:
                shutil.copyfile(current, saved)
                break
        time.sleep(20)
    path = WORK / 'large/work/refined/evolve.py'
    sys.argv = [str(path),str(p),'114',str(SUBSTEPS),str(RANK[p]),'100',str(end)]
    spec = importlib.util.spec_from_file_location('bridge_engine', path)
    engine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    anchor = rows(p)[F(START)]
    with np.load(saved) as z:
        i, inc, disc = map(int, z['bookkeeping'])
        assert i == START*STEPS and F(inc,10**13) == F(anchor['range_error'])
        assert F(disc,10**13) == F(anchor['discard_error'])
        engine.a = [z[f'site_{j}'] for j in range(114)]
    obs = engine.read_profile()
    assert (obs[56],obs[57]) == (float(anchor['y28']),float(anchor['u28']))
    inc = disc = 0
    with (HERE / f'bridge_{p}.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['t','range_error','discard_error','y28','u28'])
        for i in range(1,(end-START)*SUBSTEPS+1):
            inc,disc = step(engine,inc,disc)
            obs = engine.read_profile()
            w.writerow([START+F(i,SUBSTEPS),F(inc,10**13),F(disc,10**13),obs[56],obs[57]])
            f.flush()


def verify(improved=False):
    sys.path.insert(0,str(WORK/'continuation'))
    import prefix as old
    original = old.best
    high, dense, initial, start = {},{},{},{}
    for p in (1,2):
        high[p] = rows(p)
        with (HERE / f'bridge_{p}.csv').open() as f:
            dense[p] = {F(r['t']):r for r in csv.DictReader(f)}
        initial[p],branch,_,_ = old.choose(p,F(100),28)
        assert branch == 'mid'
        if improved:
            from transfer100 import transferred_radius
            initial[p] = transferred_radius(p)
        start[p] = advance_radius(old,p,initial[p],high[p][START],100,F(START),STEPS,improved)

    @cache
    def best(p,t):
        options = []
        if t in high[p]:
            r = high[p][t]
            cost = advance_radius(old,p,initial[p],r,100,t,STEPS,improved)
            options.append((cost,r,'high'))
        if t in dense[p]:
            r = dense[p][t]
            cost = advance_radius(old,p,start[p],r,START,t,SUBSTEPS,improved)
            options.append((cost,r,'bridge'))
        try:
            options.append(original(p,t))
        except ValueError:
            pass
        return min(options,key=lambda item:item[0])

    old.best = best
    if improved:
        from spherical28 import cap
        def spherical(row,n,s,d,pieces):
            return cap(row,old.cf.core.fine.radius(row,n,s),d)
        old.cf.core.fine.asym = spherical
    times = [F(START), *sorted(dense[1].keys() & dense[2].keys())]
    assert len(times)>1 and all(b-a == F(1,SUBSTEPS) for a,b in zip(times,times[1:]))
    output=HERE/('bridge_improved_cells.csv' if improved else 'bridge_cells.csv')
    with output.open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['left','right','covered_to','G0_lower','G1_lower','curv_upper','G_lower',
                    'A_left_source','B_left_source','A_radius_left_upper','B_radius_left_upper'])
        for a,b in zip(times,times[1:]):
            lo,hi = old.g(a),old.g(b)
            k = old.curve(a,b)
            def lower(x):
                return old.minimum(a,b,lo,hi,x-a,k)
            end = b
            if lower(b)<=F(1,10**7):
                yes,no = 0,10000
                while no-yes>1:
                    m=(yes+no)//2
                    if lower(a+(b-a)*F(m,10000))>F(1,10**7):
                        yes=m
                    else:
                        no=m
                end=a+(b-a)*F(yes,10000)
            w.writerow([a,b,end,old.decimal(lo),old.decimal(hi),old.decimal(k) if k else '',
                        old.decimal(lower(end)),best(2,a)[2],best(1,a)[2],
                        old.decimal(old.up(best(2,a)[0])),old.decimal(old.up(best(1,a)[0]))])
            f.flush()
            if end<b:
                break
    print('contiguous endpoint',end,float(end))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('operation',choices=['evolve','verify'])
    parser.add_argument('--p',type=int,choices=[1,2])
    parser.add_argument('--end',type=int,default=108)
    parser.add_argument('--improved',action='store_true')
    args = parser.parse_args()
    if args.operation == 'evolve':
        evolve(args.p,args.end)
    else:
        verify(args.improved)
