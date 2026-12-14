"""Recompute the 50-to-100 bridge, keeping one restartable tensor checkpoint."""
import csv
import importlib.util
import os
import sys
import time
from fractions import Fraction as F

from forward28 import HERE, WORK
from high28 import step
from pilot50 import checkpoint

STEPS=36
RANK={2:112,1:90}
STORE=HERE/'高键维检查点'


def single_thread():
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
                      BLIS_NUM_THREADS='1')


def getrow(file,t):
    with file.open() as f:
        return next(row for row in csv.DictReader(f) if F(row['t'])==t)


def start_ledger(p):
    sys.path.insert(0,str(WORK/'continuation'))
    import prefix as old
    from continue_witness import tail
    from retime import gain
    boundary=tail(72,F(50),F(p,4))
    error=F('4e-6')+boundary
    source=old.PRIOR/'next-certs/next-shell'
    for steps,rank,end,elapsed in ((144,36,40,40),(192,48,50,10)):
        row=getrow(source/f'run_{p}_72_{steps}_{rank}.csv',end)
        error+=F(row['range_error'])+F(row['discard_error'])+old.cf.sharp(72,steps,F(elapsed),F(p,4))
    e,kind,prior,_=old.choose(p,F(100),28)
    assert kind=='mid'
    def split(steps):
        return old.cf.sharp(114,steps,F(50),F(p,4))-gain(p,steps,F(50),F(100))
    inherited=error+F(prior['range_error'])+F(prior['discard_error'])+F('2e-6')+split(32)
    assert abs(inherited-e)<F('1e-12') and 0<split(STEPS)<split(32)
    return error,boundary,split(STEPS),row


def run(p):
    single_thread()
    import numpy as np
    error,boundary,split,ref=start_ledger(p)
    print('verified initial error, 72-to-114 tail, split bound',*(float(x) for x in (error,boundary,split)),flush=True)
    path=WORK/'large/work/refined/evolve.py'
    sys.argv=[str(path),str(p),'114',str(STEPS),str(RANK[p]),'100','135']
    spec=importlib.util.spec_from_file_location('new_bridge_engine',path)
    engine=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    engine.a=checkpoint(p)
    data=engine.read_profile()
    assert max(abs(data[2*d+k]-float(ref[f'{letter}{d}']))
               for d in range(23) for k,letter in enumerate('yu'))<1e-12
    STORE.mkdir(exist_ok=True)
    current=STORE/f'improve50_{p}.npz'
    path=HERE/f'improve50_{p}.csv'
    start=50*STEPS
    inc=disc=0
    records=[]
    if current.exists():
        with np.load(current) as z:
            start,inc,disc=map(int,z['bookkeeping'])
            engine.a=[z[f'site_{j}'] for j in range(114)]
        with path.open() as f:
            records=[r for r in csv.DictReader(f) if F(r['t'])*STEPS<=start]
        assert records and F(records[-1]['t'])*STEPS==start
    offset=float(records[-1]['seconds']) if records else 0
    began=time.monotonic()
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['t','range_error','discard_error','y28','u28','seconds'])
        writer.writeheader()
        writer.writerows(records)
        f.flush()
        for i in range(start+1,100*STEPS+1):
            inc,disc=step(engine,inc,disc)
            if i%(STEPS//2)==0:
                data=engine.read_profile()
                writer.writerow(dict(t=F(i,STEPS),range_error=F(inc,10**13),discard_error=F(disc,10**13),
                                     y28=data[56],u28=data[57],seconds=offset+time.monotonic()-began))
                f.flush()
            if i%STEPS==0:
                pending=current.with_suffix('.new.npz')
                np.savez(pending,bookkeeping=np.array([i,inc,disc],dtype=np.int64),
                         **{f'site_{j}':a for j,a in enumerate(engine.a)})
                pending.replace(current)


if __name__=='__main__':
    run(int(sys.argv[1]))
