"""Enclose the boundary charge throughout 50..100 on the exact 114-site chain."""
import csv
import importlib.util
import sys
from fractions import Fraction as F
from functools import cache

from forward28 import HERE, WORK
from high28 import step
from improve50 import single_thread, start_ledger
from pilot50 import checkpoint

STEPS = 20


def evolve(p):
    single_thread()
    import numpy as np
    path = WORK / "large/work/refined/evolve.py"
    rank = {1: 40, 2: 48}[p]
    sys.argv = [str(path), str(p), "114", str(STEPS), str(rank), "100", "135"]
    spec = importlib.util.spec_from_file_location("evolution", path)
    engine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    engine.a = checkpoint(p)
    inc = disc = 0
    with (HERE / f"edge_{p}.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["t", "range_error", "discard_error", "q"])
        for i in range(50*STEPS+1):
            if i:
                inc, disc = step(engine, inc, disc)
            if i % (STEPS//4):
                continue
            pair = (engine.a[0][0] @ engine.a[1].reshape(engine.a[1].shape[0], -1)).reshape(2, 2, -1)
            weights = np.sum(np.abs(pair)**2, axis=2)
            assert .98 < weights.sum() < 1.02
            q = (weights[0,1]+weights[1,0]+2*weights[1,1])/weights.sum()
            if i in (0, 50*STEPS):
                data = engine.read_profile()
                assert abs(data[0]+data[2]-q) < 1e-12
            writer.writerow([50+F(i,STEPS), F(inc,10**13), F(disc,10**13), q])
            f.flush()


def split_bound(steps, cubic, duration=50):
    from retime import degree
    h = F(1, steps)
    tail = F(253,100)*114*(4*h)**8/(9*(1-4*h))
    # The exact three-site commutator norm is sqrt(315)/8 < 9/4.
    return cubic*h*h/24 + duration*(3*h**3/128 + sum(degree(k)*h**k/(k+1) for k in range(4,8)) + tail)


def late_cells(p):
    single_thread()
    sys.path.insert(0,str(WORK/"continuation"))
    import prefix as old
    from retime import err, moments, sources
    def root(x):
        return old.sqrtb(x)[1]
    mean, second = moments(F(p,4))
    sigma = root(second-mean**2)
    static_q = F(3415,1000)*F(p,4)
    grid = {100+F(i,4): static_q for i in range(141)}
    for name, n, records, _ in sources(p, True):
        if n != 114:
            continue
        for t, row in records.items():
            if t not in grid or "y0" not in row or "y1" not in row:
                continue
            radius = err(p,name,t,True)
            measured = F(row["y0"])+F(row["y1"])+F(2,10**6)
            grid[t] = min(grid[t], measured+2*radius, (root(measured)+root(F(2))*radius)**2)
    with (HERE/f"edge_late_{p}.csv").open("w",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["start","end","q_upper","cubic_upper"])
        for t in list(grid)[:-1]:
            end = t+F(1,4)
            q = min(static_q,max(grid[t],grid[end])+F(3,256))
            cap = sigma+root(F(9,8)*q)
            writer.writerow([t,end,old.decimal(old.up(q)),old.decimal(old.up(cap))])
    for steps in (24,32):
        print(p,steps,"extra saving to 133.5",float(late_saving(p,steps,100,F(267,2))))


@cache
def late_table(p):
    with (HERE/f"edge_late_{p}.csv").open() as f:
        table = {F(row["start"]):F(row["cubic_upper"]) for row in csv.DictReader(f)}
    assert set(table) == {100+F(i,4) for i in range(140)}
    return table


@cache
def late_saving(p,steps,start,end):
    """Extra credit relative to retime's sharp minus gain, for this segment only."""
    from retime import gain, sharp
    start,end = F(start),F(end)
    assert 100 <= start <= end <= 135 and (4*start).denominator == 1
    assert steps % 4 == 0 and (steps*(end-start)).denominator == 1
    if start == end:
        return F(0)
    table = late_table(p)
    cubic = F(0)
    t = start
    while t < end:
        stop = min(t+F(1,4),end)
        cubic += (stop-t)*table[t]
        t = stop
    prior = sharp(114,steps,end-start,F(p,4))-gain(p,steps,start,end)
    return max(F(0),prior-split_bound(steps,cubic,end-start))


def certify(p):
    single_thread()
    initial, _, previous36, _ = start_ledger(p)
    import prefix as old
    from retime import gain, moments, sharp
    from charge import matrices
    for count, expected in ((1,99), (2,315)):
        h2, _, d8 = matrices(3,count)
        comm = h2@d8 - d8@h2
        assert (comm == -comm.T).all() and int((comm*comm).sum()) == 8*expected
    assert 315 < 18**2
    def root(x):
        return old.sqrtb(x)[1]
    mean, second = moments(F(p,4))
    sigma = root(second-mean**2)
    static_q = F(3415,1000)*F(p,4)
    coarse = split_bound(STEPS, 50*(sigma+root(F(9,8)*static_q)))
    with (HERE/f"edge_{p}.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 201
    caps = []
    for j, row in enumerate(rows):
        assert F(row["t"]) == 50+F(j,4)
        radius = initial + F(row["range_error"]) + F(row["discard_error"]) + F(2,10**6) + coarse*j/200
        measured = F(row["q"])+F(2,10**6)
        caps.append(min(static_q, (root(measured)+root(F(2))*radius)**2))
    # ||q''|| <= 3/2. Linear interpolation costs at most (3/2)*(1/4)^2/8.
    cells = [min(static_q, max(a,b)+F(3,256)) for a,b in zip(caps,caps[1:])]
    cubic = sum(sigma+root(F(9,8)*q) for q in cells)/4
    with (HERE/f"edge_saving_{p}.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["steps", "old_split_upper", "new_split_upper", "saving_lower", "max_q_upper"])
        for steps in (32, 36):
            previous = sharp(114,steps,F(50),F(p,4))-gain(p,steps,F(50),F(100))
            if steps == 36:
                assert previous == previous36
            refined = split_bound(steps,cubic)
            assert refined < previous
            result = [steps, old.decimal(old.up(previous)), old.decimal(old.up(refined)),
                      old.decimal(old.down(previous-refined)), old.decimal(old.up(max(cells)))]
            writer.writerow(result)
            print(p, result)


if __name__ == "__main__":
    action, p_arg = sys.argv[1:]
    {"evolve": evolve, "certify": certify, "late": late_cells}[action](int(p_arg))
