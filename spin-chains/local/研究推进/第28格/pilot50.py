"""Compare the first half-unit of a possible rerun of the inherited error budget."""
import csv
import hashlib
import importlib.util
import io
import math
import os
import sys
import time
import zipfile
from fractions import Fraction as F

from forward28 import HERE, PROJECT, WORK
from high28 import step

HASHES = {
    1:'a149787e55da5b58bfa61271f9719db6198a5ab1e8e4cea65834e01a6f347820',
    2:'679acad5fcd77eb60cc728349e15c17720c4eb7ba556e8de30a51ed697643cc0',
}


def checkpoint(p):
    import numpy as np
    name = f'next-shell/state_{p}_72_192_48_50.npz'
    for archive,prefix in [('Arrival_and_Order_Evidence.zip',''),
                           ('XXX_Reversal_Evidence_II.zip','input/prior/next-certs/')]:
        with zipfile.ZipFile(PROJECT/'资料库原件'/archive) as z:
            data=z.read(prefix+name)
        assert hashlib.sha256(data).hexdigest() == HASHES[p]
    with np.load(io.BytesIO(data)) as z:
        sites=[z[f'arr_{i}'] for i in range(72)]
    spin=np.array([math.sqrt(1-p/4),math.sqrt(p/4)],dtype=np.complex128).reshape(1,2,1)
    return sites+[spin.copy() for _ in range(42)]


def main():
    os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    sys.path.insert(0,str(WORK/'continuation'))
    import prefix as old
    from retime import gain
    path=WORK/'large/work/refined/evolve.py'
    steps=36
    with (HERE/'pilot50.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['pnum','rank','steps','local_seconds','discard_at_50p5',
                         'archived_discard_at_50p5','discard_ratio','abs_y28_change','abs_u28_change',
                         'archived_discard_at_100','archived_split_50_to_100','new_split_budget_50_to_100'])
        for p,rank in ((2,112),(1,90)):
            sys.argv = [str(path),str(p),'114',str(steps),str(rank),'100','135']
            spec=importlib.util.spec_from_file_location('pilot_engine',path)
            engine=importlib.util.module_from_spec(spec)
            spec.loader.exec_module(engine)
            engine.a=checkpoint(p)
            start=time.monotonic()
            inc=disc=0
            for _ in range(steps//2):
                inc,disc=step(engine,inc,disc)
            elapsed=time.monotonic()-start
            data=engine.read_profile()
            rows=next(r for name,_,r,_ in old.sources(p,True) if name=='mid')
            ref=rows[F(101,2)]
            def split(s):
                return old.cf.sharp(114,s,F(50),F(p,4))-gain(p,s,50,100)
            writer.writerow([p,rank,steps,elapsed,disc*1e-13,ref['discard_error'],
                             disc*1e-13/float(ref['discard_error']),abs(data[56]-float(ref['y28'])),
                             abs(data[57]-float(ref['u28'])),rows[F(100)]['discard_error'],
                             float(split(32)),float(split(steps))])
            f.flush()


if __name__=='__main__':
    main()
