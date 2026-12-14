"""Reconstruct certified half-line W lower bounds from original archive #40."""
import csv
import sys
from fractions import Fraction as F
from functools import cache
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/"第28格"))
from forward28 import WORK, prepare

if not (WORK/"continuation/prefix.py").exists():
    prepare()
sys.path.insert(0,str(WORK/"continuation"))
import prefix as old
from bell_sites import arc_interval, clip, mixed_coord


@cache
def record(p,t,inner):
    if not inner and t>50:
        e,key,row,_ = old.choose(p,t,24)
        assert 0<e<F(1,4) and all(f"u{d}" in row for d in range(20,27))
        return key,114,row,e
    if t <= 50:
        key = "early" if inner else "init"
    elif t <= 100:
        key = "tube50" if t<=70 else "tube70" if t<=90 else "tube80"
    elif p==1 or t<=125:
        key = "new"
    elif t<=134:
        key = "fast110"
    else:
        key = "ext130"
    _,n,rows,radius = next(r for r in old.sources(p,True) if r[0]==key)
    row = rows[t]
    e = radius(row,t)
    assert 0 < e < F(1,4)
    return key,n,row,e


@cache
def trace_error(n,d,p):
    # The archive's nonnegative propagation envelopes increase with time.
    if n==102:
        return old.vol(102,d,50,p)
    if n==72:
        return old.vol(72,d,50,p)
    if n==92:
        return old.vol(92,d,70,p)
    assert n==114
    return old.cf.volume(114,d,F(135),p,b=6)


def lower(p,d,t):
    _,n,row,e = record(p,t,d<20)
    if p==2:
        v = mixed_coord(row,d,e)[0]
    else:
        b = 2*F(row[f"u{d}"])
        eps = F("2e-6")
        v = arc_interval(clip(b-eps),clip(b+eps),e)[0]
    # Bloch vectors differ by at most twice the trace distance. Each
    # squared length, including the transverse projection, is 2-Lipschitz.
    return max(F(0),v*v-4*trace_error(n,d,p))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tmp = HERE/"nodes.new"
    with tmp.open("w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["d","t","W_lower"])
        for d in (*range(20,27),*range(1,20)):
            writer.writerow([d,0,"-0.25"])
            for j in range(1,101 if d<5 else 271):
                t = F(j,2)
                w = lower(2,d,t)+lower(1,d,t)-1
                assert -1<=w<=1
                writer.writerow([d,str(t),old.decimal(old.down(w))])
            stream.flush()
            print("Recovered through site",d,flush=True)
    tmp.replace(HERE/"nodes.csv")


if __name__=="__main__":
    main()
