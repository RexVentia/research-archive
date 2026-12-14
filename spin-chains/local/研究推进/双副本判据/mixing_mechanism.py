"""Enclose diagonal and local mixing entropy differences on the same time cells."""
import csv
import io
import json
from fractions import Fraction as F
from zipfile import ZipFile

from certify_window import HERE, ZIP, envelope, moments
from margin_check import j_bounds


def cover(nodes, fourth):
    upper = envelope(nodes, fourth)[2]
    lower = -envelope([(-hi, -lo) for lo, hi in nodes], fourth)[2]
    return max(0, lower), min(1, upper)


def j_range(nodes):
    lo, hi = nodes
    assert 0 <= lo <= hi < 1
    return j_bounds(lo, 80)[0], j_bounds(hi, 80)[1]


def subtract(a, b):
    return a[0]-b[1], a[1]-b[0]


def main():
    tables = {}
    with ZipFile(ZIP) as z:
        for p in (2, 4):
            raw = z.read(f"new-round/entropy/outer_{p}.csv").decode()
            tables[p] = {(F(r["time"]), int(r["d"])): r for r in csv.DictReader(io.StringIO(raw))}
    fourth = {p: moments(F(1, p))[2] for p in tables}
    cells = []
    for d in (3, 4, 5):
        first = 195 if d < 5 else 237
        for i in range(first, 317, 2):
            axial, radial = {}, {}
            for p in tables:
                rows = [tables[p][F(j, 16), d] for j in (i-2, i, i+2, i+4)]
                z2 = cover([(F(r["axial2_lo"]), F(r["axial2_hi"])) for r in rows], fourth[p]/2)
                mix = cover([(F(r["mixed_lo"]), F(r["mixed_hi"])) for r in rows], fourth[p])
                axial[p] = j_range(z2)
                radial[p] = j_range((1-mix[1], 1-mix[0]))
            # Both entropies are ln(2)-J. Subtraction cancels the logarithm.
            diagonal = subtract(axial[4], axial[2])
            mixed = subtract(radial[4], radial[2])
            gap = subtract(diagonal, mixed)
            assert 0 < diagonal[0] and gap[1] < 0
            cells.append(dict(d=d, left=F(i, 16), right=F(i+2, 16),
                              diagonal=diagonal, mixed=mixed, gap=gap))
    for sites, start in [((3, 4), 195), ((3, 4, 5), 237)]:
        rows = [r for r in cells if r["d"] in sites and r["left"] >= F(start, 16)]
        assert len(rows) == len(sites)*(317-start)//2
        print(sites, start, {k: (float(min(r[k][0] for r in rows)),
                                  float(max(r[k][1] for r in rows)))
                             for k in ("diagonal", "mixed", "gap")})
    (HERE/"mixing_cells.json").write_text(json.dumps(cells, default=str, indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    main()
