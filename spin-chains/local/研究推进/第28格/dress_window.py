"""Extend corrected single-site bounds to closed time cells on the half-line."""
import argparse
import csv
from fractions import Fraction as F

from dress_certificate import HERE, old, point, upper

H = F(1,32)


def table(name,times):
    with (HERE/name).open() as f:
        data = {F(row["t"]):row for row in csv.DictReader(f)}
    assert set(times) <= set(data)
    return data


def radial_square(cap):
    row = {"y28":cap["occupation"], "u28":cap["coherence_abs"]}
    c = old.mixed_coord(row,28,F(cap["radius"]))[0]
    return (old.sqrtb(1-c*c)[1]+2*F(cap["volume"]))**2


def curvature(left,right,positive):
    # The two-copy fourth central moments are 3/4 for both tilts.
    # |(1-|r|^2)''| <= 4*(sqrt(3/4)+1/2) < 6.
    a,b = [old.sqrtb(max(radial_square(left[p]),radial_square(right[p]))+6*H*H/8)[1]
           for p in (2,1)]
    assert 0 < a < 1 and 0 < b < 1
    k = old.mass(2)*old.atanh_up(a)+old.mass(1)*old.atanh_up(b)
    if positive:
        return k+old.atanh_up(a)/a
    return k+F(3,4)*old.atanh_up(b)/b


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--positive",action="store_true",help="Bound G from below on 110..110.5.")
    modes.add_argument("--early",action="store_true",help="Bound G from above on 130..130.75.")
    args = parser.parse_args()
    positive = args.positive
    start,count = (110,17) if positive else (130,25) if args.early else (132,49)
    times = [start+j*H for j in range(count)]
    caps = {t:{} for t in times}
    for p in (2,1):
        raw,measured = table(f"dense{start}_{p}.csv",times),table(f"dress{start}_{p}.csv",times)
        for t in times:
            info = {axis:tuple(F(measured[t][axis+"_"+key]) for key in ("x","dx","ex","edx"))
                    for axis in "XYZ"}
            caps[t][p] = point(p,t,28,raw[t],info,1600)
    # In positive mode enclose -G from above, then convert the output back to G.
    first,second = (1,2) if positive else (2,1)
    bound = {t:F(v[first]["upper"])-F(v[second]["lower"]) for t,v in caps.items()}
    name = {110:"dressed_positive.csv",130:"dressed_early.csv",132:"dressed_window.csv"}[start]
    with (HERE/name).open("w",newline="") as f:
        writer = csv.writer(f)
        if positive:
            writer.writerow(["left","right","G_left_lower","G_right_lower","G2_upper","G_cell_lower"])
        else:
            writer.writerow(["left","right","G_left_upper","G_right_upper","minus_G2_upper","G_cell_upper"])
        def display(x):
            return old.decimal(old.down(-x)) if positive else upper(x)
        for t,u in zip(times,times[1:]):
            k = curvature(caps[t],caps[u],positive)
            # Exact maximum of the quadratic upper interpolant on this cell.
            x = max(F(0),min(H,H/2+(bound[u]-bound[t])/(k*H)))
            value = bound[t]+(bound[u]-bound[t])*x/H+k*x*(H-x)/2
            writer.writerow([t,u,display(bound[t]),display(bound[u]),upper(k),display(value)])
            if value < 0:
                print(t,u,display(value))


if __name__ == "__main__":
    main()
