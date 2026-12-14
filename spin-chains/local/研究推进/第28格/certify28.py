"""Join new 1/24 time nodes to the published positive-order prefix."""
import csv
from functools import cache
from fractions import Fraction as F
import sys
from forward28 import HERE, WORK, STEPS


def main():
    sys.path.insert(0, str(WORK / "continuation"))
    import prefix as old
    from retime import gain
    runs = {}
    starts = {}
    for p in (1, 2):
        with (HERE / f"forward_{p}.csv").open() as f:
            runs[p] = {F(row["t"]): row for row in csv.DictReader(f)}
        starts[p], branch, _, _ = old.choose(p, F(100), 28)
        assert branch == "mid"
    old_best = old.best

    @cache
    def best(p, t):
        row = runs[p][t]
        error = (starts[p] + F(row["range_error"]) + F(row["discard_error"])
                 + F(2, 10**6) + old.cf.sharp(114, STEPS, t-100, F(p, 4))
                 - gain(p, STEPS, F(100), t))
        candidates = [(error, row, "forward")]
        try:
            candidates.append(old_best(p, t))
        except ValueError:
            pass
        return min(candidates, key=lambda x: x[0])

    old.best = best
    nodes = sorted(runs[1].keys() & runs[2].keys())
    assert nodes[0] == F(415, 4) and nodes[-1] >= 105
    assert all(b-a == F(1, STEPS) for a,b in zip(nodes,nodes[1:]))
    # Decimal strings are printed outward by the archived verifier.
    dec = old.decimal
    with (HERE / "cells.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["left", "right", "G0_lower", "G1_lower", "curv_upper",
                         "G_lower", "A_radius_left_upper", "B_radius_left_upper"])
        for t,u in zip(nodes, nodes[1:]):
            a,b=old.g(t),old.g(u)
            k=old.curve(t,u)
            h=u-t
            # convex quadratic pointwise envelope, minimum on the whole cell.
            lower=old.minimum(t,u,a,b,h,k)
            writer.writerow([str(t),str(u),dec(old.down(a)),dec(old.down(b)),
                             dec(old.up(k)) if k else "",dec(old.down(lower)),
                             dec(old.up(best(2,t)[0])),dec(old.up(best(1,t)[0]))])
            f.flush()
    with (HERE / "cells.csv").open() as f:
        end = nodes[0]
        for row in csv.DictReader(f):
            if F(row["G_lower"]) <= 0:
                print("first inconclusive cell", row)
                break
            assert F(row["left"]) == end
            end = F(row["right"])
    print("contiguous full-cell endpoint", end)
    # Round to the next tenth if the first partial cell also certifies it.
    left, right = F(row["left"]), F(row["right"])
    target = F((left*10).__ceil__(), 10)
    if left < target <= right and row["curv_upper"]:
        h, x = right-left, target-left
        l0,l1,K = F(row["G0_lower"]),F(row["G1_lower"]),F(row["curv_upper"])
        slope = (l1-l0)/h
        qend = l0+slope*x-K*x*(h-x)/2
        if slope-K*h/2+K*x <= 0 and qend>0:
            print("partial cell endpoint", target, "lower", dec(old.down(qend)))
            end=target
    print("contiguous endpoint", end)


if __name__ == "__main__":
    main()


