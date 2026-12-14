"""Verify the half-line gap after rotating out the conserved part of the split error."""
import argparse
import csv
import hashlib
import sys
from fractions import Fraction as F

from certify_high28 import advance_radius
from forward28 import HERE, WORK
from improve50 import single_thread
from transfer100 import transferred_radius
from watch28 import destination, rows

single_thread()
sys.path.insert(0,str(WORK/"continuation"))
import numpy as np
import prefix as old
from retime import moments
from dress_operators import second_bound
from dress_readout import readout
from spherical28 import cap

TIMES = (F(130), F(132), F(267,2), F(134), F(135))


def upper(x):
    return old.decimal(old.up(x))


def rotation(p, t):
    alpha = F(50,24*36**2) + (t-100)/(24*32**2)
    mean, second = moments(F(p,4))
    sigma_lo = old.sqrtb(second-mean**2)[0]
    # Integral of sigma*(1-3*alpha/2) with respect to the rotation angle.
    saving = sigma_lo*(alpha-3*alpha**2/4)
    assert 0 < saving < alpha < F(1,200)
    return alpha, saving


def rotated_center(info, d, alpha):
    coords, errors = [], []
    for axis in "XYZ":
        value, slope, err, slope_err = info[axis]
        coords.append(value+alpha*slope)
        errors.append(err+alpha*slope_err)
    x,y,z = coords
    # SU(2) covariance of both nested bulk commutators bounds the remainder
    # along every unit vector by the same norm as for Z.
    delta = old.sqrtb(sum(e*e for e in errors))[1]+alpha**2*second_bound()/2
    limit = old.sqrtb(x*x+y*y+z*z)[1]+delta
    assert limit < 1
    cap_cost = delta/(2*old.sqrtb(1-limit**2)[0])
    b = old.sqrtb(x*x+y*y)[1]
    assert b*b-(x*x+y*y) < F(1,10**10)
    # Round each Bloch component to 1e-10 before the existing 2e-6 padding.
    row = {f"y{d}":upper((1-z)/2), f"u{d}":upper(b/2)}
    return row,cap_cost


def point(p,t,d,raw,info,pieces):
    radius = advance_radius(old,p,transferred_radius(p),raw,100,t,32,improved=True)
    alpha,saving = rotation(p,t)
    row,cost = rotated_center(info,d,alpha)
    if d == 28:
        assert abs(info["Z"][0]-(1-2*F(raw["y28"]))) < F(2,10**6)
        transverse = old.sqrtb(info["X"][0]**2+info["Y"][0]**2)[1]
        assert abs(transverse-2*F(raw["u28"])) < F(2,10**6)
    effective = radius-saving+cost
    assert 0 < effective < F(1,10)
    if t >= 130:
        lo,hi = cap(row,effective,d)
    else:
        old.cf.core.fine.radius = lambda *_: effective
        lo,hi = old.cf.core.fine.asym(row,114,1,d,pieces=pieces)
    v = min(old.cf.volume(114,d,t,p,b=b) for b in (6,7,8))
    pad = old.cf.entropy_padding(row,p,d,effective,v)
    return dict(lower=old.decimal(old.down(lo-pad)),upper=upper(hi+pad),
                alpha=str(alpha),base_radius=upper(radius),
                saving=old.decimal(old.down(saving)),center_cost=upper(cost),
                radius=upper(effective),volume=upper(v),entropy_pad=upper(pad),
                occupation=row[f"y{d}"],coherence_abs=row[f"u{d}"])


def enclose(p,t,sites):
    path = destination(p,t)
    with path.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest() == path.with_suffix(".sha256").read_text().split()[0]
    raw = rows(p)[t]
    results = {}
    with np.load(path) as state:
        i,inc,disc = map(int,state["bookkeeping"])
        assert i == 32*t and F(inc,10**13) == F(raw["range_error"])
        assert F(disc,10**13) == F(raw["discard_error"])
        for d in sites:
            results[d] = point(p,t,d,raw,readout(state,d),3200)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times",nargs="+",type=F,choices=TIMES,default=TIMES)
    parser.add_argument("--sites",nargs="+",type=int,choices=(28,29,30),default=(28,29,30))
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    output = HERE/"dressed_intervals.csv"
    records = {}
    if output.exists():
        with output.open() as f:
            records = {(F(r["t"]),int(r["d"])):r for r in csv.DictReader(f)}
    for t in args.times:
        a,b = [enclose(p,t,args.sites) for p in (2,1)]
        for d in args.sites:
            lo = F(a[d]["lower"])-F(b[d]["upper"])
            hi = F(a[d]["upper"])-F(b[d]["lower"])
            assert lo <= hi
            result = dict(t=str(t),d=d,G_lower=old.decimal(old.down(lo)),G_upper=upper(hi))
            for label,cap in (("A",a[d]),("B",b[d])):
                result.update({label+"_"+key:value for key,value in cap.items()})
            print(t,d,result["G_lower"],result["G_upper"],flush=True)
            records[t,d] = result
        temporary = output.with_suffix(".new")
        with temporary.open("w",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(result))
            writer.writeheader()
            writer.writerows(records[key] for key in sorted(records))
        temporary.replace(output)


if __name__ == "__main__":
    main()
