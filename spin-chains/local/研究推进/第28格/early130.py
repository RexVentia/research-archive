"""Retain the 130 anchor and the 25 single-step readings up to 130.75."""
import csv
import importlib.util
import shutil
import sys
from fractions import Fraction as F

from forward28 import HERE, WORK
from high28 import RANK, STEPS, step
from improve50 import single_thread
from watch28 import check_file, destination, rows


def run(p):
    single_thread()
    import numpy as np
    from dress_readout import readout
    anchor=destination(p,130)
    anchor.parent.mkdir(exist_ok=True)
    if not anchor.exists():
        shutil.copyfile(WORK.parent/f'anchor_130_{p}.npz',anchor)
    check_file(anchor,p,130)
    path=WORK/'large/work/refined/evolve.py'
    sys.argv=[str(path),str(p),'114',str(STEPS),str(RANK),'100','135']
    spec=importlib.util.spec_from_file_location('early_engine',path)
    engine=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    with np.load(anchor) as z:
        start,inc,disc=map(int,z['bookkeeping'])
        assert start==130*STEPS
        engine.a=[z[f'site_{j}'] for j in range(114)]
    with ((HERE/f'dense130_{p}.csv').open('w',newline='') as f,
          (HERE/f'dress130_{p}.csv').open('w',newline='') as g):
        dense,dress=csv.writer(f),csv.writer(g)
        dense.writerow(['t','range_error','discard_error','y28','u28'])
        dress.writerow(['t',*(f'{axis}_{k}' for axis in 'XYZ' for k in ('x','dx','ex','edx'))])
        for i in range(25):
            if i:
                inc,disc=step(engine,inc,disc)
            t=F(start+i,STEPS)
            data=engine.read_profile()
            values=(F(inc,10**13),F(disc,10**13),data[56],data[57])
            if (t*4).denominator==1:
                ref=rows(p)[t]
                assert values==(F(ref['range_error']),F(ref['discard_error']),float(ref['y28']),float(ref['u28']))
            obs=readout({f'site_{j}':a for j,a in enumerate(engine.a)},28)
            dense.writerow((t,*values))
            dress.writerow([t,*(v for axis in 'XYZ' for v in obs[axis])])
            f.flush()
            g.flush()


if __name__=='__main__':
    run(int(sys.argv[1]))
