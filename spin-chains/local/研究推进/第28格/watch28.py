"""Keep full late checkpoints and verify the 133.5 replay against its reference row."""
import csv
import hashlib
import importlib.util
import os
import shutil
import subprocess
import sys
import time
from fractions import Fraction as F

from forward28 import HERE, WORK
from high28 import RANK, STEPS, step

KEEP = HERE / '高键维检查点'
LATE = (132, 134, 135)
WITNESS = F(267, 2)


def destination(p, t):
    tag = '133p5' if t == WITNESS else str(t)
    return KEEP / f'state_{p}_{tag}.npz'


def anchor_path(p,t):
    archived=destination(p,t)
    if not archived.exists():
        return WORK.parent/f'anchor_{t}_{p}.npz'
    expected=archived.with_suffix('.sha256').read_text(encoding='ascii').split()[0]
    with archived.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==expected
    return archived


def archive_early():
    KEEP.mkdir(exist_ok=True)
    for p in (1,2):
        for t in (104,106,108):
            source=anchor_path(p,t)
            target=destination(p,t)
            if source!=target:
                shutil.copyfile(source,target)
            check_file(target,p,t)
            assert anchor_path(p,t)==target
            print('verified',target.name,flush=True)


def rows(p):
    path=HERE / f'high28_{p}.csv'
    if not path.exists():
        return {}
    with path.open() as f:
        return {F(r['t']): r for r in csv.DictReader(f) if r.get('seconds')}


def tensor_time(file):
    import numpy as np
    with np.load(file) as z:
        return F(int(z['bookkeeping'][0]), STEPS)


def check_file(file, p, t):
    import numpy as np
    with np.load(file) as z:
        i, inc, disc = map(int, z['bookkeeping'])
        assert F(i, STEPS) == t and len(z.files) == 115
        r = rows(p)[t]
        assert F(inc, 10**13) == F(r['range_error'])
        assert F(disc, 10**13) == F(r['discard_error'])
        bond = 1
        for j in range(114):
            a = z[f'site_{j}']
            assert a.ndim == 3 and a.shape[:2] == (bond, 2)
            assert a.dtype == np.complex128 and np.isfinite(a).all()
            bond = a.shape[2]
        assert bond == 1
    with file.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    file.with_suffix('.sha256').write_text(f'{digest}  {file.name}\n', encoding='ascii')


def replay(p):
    os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    import numpy as np
    from dress_readout import readout
    source = WORK / 'large/work/refined/evolve.py'
    sys.argv = [str(source), str(p), '114', str(STEPS), str(RANK), '100', '135']
    spec = importlib.util.spec_from_file_location('witness_engine', source)
    engine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    with np.load(destination(p, 132)) as z:
        start, inc, disc = map(int, z['bookkeeping'])
        engine.a = [z[f'site_{i}'] for i in range(114)]
    assert start == 132 * STEPS
    end = int(WITNESS * STEPS)
    # Retain actual intermediate readings from this required replay. These nodes
    # allow curvature control between quarter times without further evolution.
    dense = {}
    dressed = {}
    for i in range(start, end + 1):
        if i != start:
            inc, disc = step(engine, inc, disc)
        data = engine.read_profile()
        dense[F(i,STEPS)] = (F(inc,10**13),F(disc,10**13),data[56],data[57])
        values = readout({f'site_{j}':a for j,a in enumerate(engine.a)},28)
        dressed[F(i,STEPS)] = tuple(v for axis in 'XYZ' for v in values[axis])
    result = destination(p, WITNESS)
    pending = result.with_suffix('.new.npz')
    np.savez(pending, bookkeeping=np.array([end, inc, disc], dtype=np.int64),
             **{f'site_{j}': a for j, a in enumerate(engine.a)})
    while WITNESS not in rows(p):
        time.sleep(30)
    references = rows(p)
    for t,values in dense.items():
        if (4*t).denominator == 1:
            r = references[t]
            assert (F(r['range_error']),F(r['discard_error']),float(r['y28']),float(r['u28'])) == values
    with (HERE/f'dense132_{p}.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['t','range_error','discard_error','y28','u28'])
        writer.writerows((t,*values) for t,values in dense.items())
    with (HERE/f'dress132_{p}.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['t',*(f'{axis}_{k}' for axis in 'XYZ' for k in ('x','dx','ex','edx'))])
        writer.writerows((t,*values) for t,values in dressed.items())
    check_file(pending, p, WITNESS)
    pending.replace(result)
    # The digest above was computed on the exact bytes that have just been renamed.
    digest_file = pending.with_suffix('.sha256')
    digest = digest_file.read_text().split()[0]
    result.with_suffix('.sha256').write_text(f'{digest}  {result.name}\n', encoding='ascii')
    digest_file.unlink()
    print('verified replay', p, result, flush=True)


def watch():
    KEEP.mkdir(exist_ok=True)
    workers = {}
    cert = None
    certified = None
    while True:
        for p in (1, 2):
            available = rows(p)
            for t in LATE:
                target = destination(p, t)
                if t not in available or target.with_suffix('.sha256').exists():
                    continue
                if max(available) == t and time.time() - (HERE / f'high28_{p}.csv').stat().st_mtime < 8:
                    continue
                current = WORK.parent / f'high28_state_{p}.npz'
                actual = tensor_time(current)
                if actual < t:
                    continue
                if actual != t:
                    raise ValueError(f'Missed state at {t} for p={p}: latest is {actual}')
                temp = target.with_suffix('.new.npz')
                shutil.copyfile(current, temp)
                assert tensor_time(temp) == t
                temp.replace(target)
                check_file(target, p, t)
                print('preserved', p, t, flush=True)
            if (p not in workers and destination(p,132).with_suffix('.sha256').exists()
                    and not destination(p,WITNESS).with_suffix('.sha256').exists()):
                workers[p] = subprocess.Popen([sys.executable, __file__, 'replay', str(p)])
        common = max(rows(1).keys() & rows(2).keys(),default=0)
        if cert and cert.poll() is not None:
            if cert.returncode:
                raise RuntimeError(f'certificate exited {cert.returncode}')
            cert = None
        if common >= 130 and common != certified and cert is None:
            cert = subprocess.Popen([sys.executable, str(HERE/'certify_high28.py'), '--incremental'])
            certified = common
        for worker in workers.values():
            if worker.poll() not in (None, 0):
                raise RuntimeError(f'replay exited {worker.returncode}')
        if (common >= 135 and cert is None and all(destination(p,t).with_suffix('.sha256').exists()
               for p in (1,2) for t in (*LATE,WITNESS))):
            with (HERE/'highrank_certificate.csv').open() as f:
                assert {F(r['t']) for r in csv.DictReader(f)} == {130+F(i,4) for i in range(21)}
            return
        time.sleep(45)


if __name__ == '__main__':
    if sys.argv[1:]==['anchors']:
        archive_early()
    elif len(sys.argv) > 1:
        replay(int(sys.argv[2]))
    else:
        watch()
