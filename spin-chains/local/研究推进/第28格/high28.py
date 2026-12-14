"""Advance the high-rank finite-chain reference and save auditable gate residuals."""
import csv
import importlib.util
import os
import shutil
import sys
import time
from fractions import Fraction as F
from math import isqrt, ceil
from forward28 import HERE, WORK

RANK, STEPS = 150, 32
END = F(135)


def step(engine, inc, disc):
    engine.a[0][:,1,:] *= engine.ex
    for right,bonds in ((True,range(113)),(False,range(112,-1,-1))):
        squared=0
        for j in bonds:
            err,projected = engine.gate(j,right)
            squared += (ceil(err*10**13)+1)**2
            inc += ceil(projected*10**13)+1
        disc += isqrt(squared) + 1
    engine.a[0][:,1,:] *= engine.ex
    return inc, disc


def run(p):
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    import numpy as np
    path = WORK / "large/work/refined/evolve.py"
    sys.argv = [str(path), str(p), "114", str(STEPS), str(RANK), "100", "135"]
    spec = importlib.util.spec_from_file_location("archived_evolution", path)
    engine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    current = WORK.parent / f"high28_state_{p}.npz"
    table = HERE / f"high28_{p}.csv"
    start = 100*STEPS
    inc = disc = 0
    fields = ["t","range_error","discard_error","y28","u28","seconds"]
    records = []
    if current.exists():
        with np.load(current) as previous:
            start,inc,disc = map(int, previous["bookkeeping"])
            engine.a = [previous[f"site_{i}"] for i in range(114)]
        with table.open() as f:
            records = [r for r in csv.DictReader(f) if F(r["t"])*STEPS <= start]
        assert records and F(records[-1]["t"])*STEPS == start
    offset_seconds = float(records[-1]["seconds"]) if records else 0
    began = time.monotonic()
    with table.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
        f.flush()
        for i in range(start+1,int(END*STEPS)+1):
            inc, disc = step(engine, inc, disc)
            if i%(STEPS//4)==0:
                data=engine.read_profile()
                writer.writerow(dict(t=str(F(i,STEPS)), range_error=str(F(inc,10**13)),
                                     discard_error=str(F(disc,10**13)),y28=data[56],u28=data[57],
                                     seconds=offset_seconds + time.monotonic()-began))
                f.flush()
                if i%(STEPS*2)==0 or i==int(END*STEPS):
                    pending=current.with_suffix(".new.npz")
                    np.savez(pending,bookkeeping=np.array([i,inc,disc],dtype=np.int64),
                             **{f"site_{j}":a for j,a in enumerate(engine.a)})
                    pending.replace(current)
                    if i in (104*STEPS,106*STEPS,108*STEPS,130*STEPS):
                        anchor = WORK.parent / f"anchor_{i//STEPS}_{p}.npz"
                        pending_anchor = anchor.with_suffix('.new.npz')
                        shutil.copyfile(current,pending_anchor)
                        pending_anchor.replace(anchor)


if __name__=="__main__":
    run(int(sys.argv[1]))
