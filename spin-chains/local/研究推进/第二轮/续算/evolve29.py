"""Continue the 114-site high-rank states from theta=135, using the original residual ledger."""
import argparse
import csv
import importlib.util
import sys
import time
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
OLD=HERE.parents[1]/'第28格'
sys.path.insert(0,str(OLD))
from forward28 import WORK
from high28 import step
from improve50 import single_thread
from watch28 import anchor_path


def run(args):
    single_thread()
    import numpy as np
    p=args.p
    steps=args.steps
    rank=args.rank or {2:40,1:34}[p]
    assert steps%4==0 and (args.end*4).denominator==1 and 1<=rank<=150
    path=WORK/'large/work/refined/evolve.py'
    sys.argv=[str(path),str(p),'114',str(steps),str(rank),'100','135']
    spec=importlib.util.spec_from_file_location('engine29',path)
    engine=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    with np.load(anchor_path(p,135)) as z:
        assert int(z['bookkeeping'][0])==135*32
        engine.a=[z[f'site_{j}'] for j in range(114)]
    inc=disc=0
    first=0
    prior=[]
    start=time.monotonic()
    name=f'{args.name}_{p}'
    if args.resume:
        with np.load(HERE/f'{name}_{float(args.resume):g}.npz') as z:
            absolute,inc,disc=map(int,z['bookkeeping'])
            assert absolute==args.resume*steps
            first=absolute-135*steps
            engine.a=[z[f'site_{j}'] for j in range(114)]
        with (HERE/f'{name}.csv').open() as f:
            history=list(csv.reader(f))[1:]
        assert F(history[-1][0])==args.resume and history[-1][-2:]==[str(steps),str(rank)]
        assert (F(history[-1][1]),F(history[-1][2]))==(F(inc,10**13),F(disc,10**13))
        start-=float(history[-1][-3])
        prior=history[:-1]
    with (HERE/f'{name}.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['t','range_error','discard_error','y0','y1','y29','u29','y30','u30','seconds','steps','rank'])
        w.writerows(prior)
        for i in range(first,int((args.end-135)*steps)+1):
            if i!=first:
                inc,disc=step(engine,inc,disc)
            if i%(steps//4):
                continue
            t=135+F(i,steps)
            data=engine.read_profile()
            if t in args.save:
                target=HERE/f'{name}_{float(t):g}.npz'
                pending=target.with_suffix('.new.npz')
                np.savez(pending,bookkeeping=np.array([int(t*steps),inc,disc],dtype=np.int64),
                         **{f'site_{j}':a for j,a in enumerate(engine.a)})
                pending.replace(target)
            w.writerow([t,F(inc,10**13),F(disc,10**13),data[0],data[2],*data[58:62],
                        round(time.monotonic()-start,3),steps,rank])
            f.flush()
            if t.denominator==1:
                print(name,t,float(F(disc,10**13)),round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('p',type=int,choices=(1,2))
    parser.add_argument('--steps',type=int,default=12)
    parser.add_argument('--rank',type=int)
    parser.add_argument('--end',type=F,default=F(150))
    parser.add_argument('--name',default='screen')
    parser.add_argument('--resume',type=F)
    parser.add_argument('--save',nargs='*',type=F,default=[])
    run(parser.parse_args())
