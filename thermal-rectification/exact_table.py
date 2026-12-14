"""Exact enumeration for rational, positive, temperature-bin conductivities.

Inputs are integral masses per bin (conductivity times temperature width).
Coordinates a,b below are dimensionless cumulative masses, rho = r/r0.
"""
from fractions import Fraction as F
from itertools import accumulate
import random


def normalized(values):
    values = [F(v) for v in values]
    if not values or any(v <= 0 for v in values):
        raise ValueError("Every bin must have positive integral mass")
    total = sum(values)
    return [F(0)] + [v / total for v in accumulate(values)]


class RationalTable:
    def __init__(self, masses_a, masses_b):
        self.a = normalized(masses_a)
        self.b = normalized(masses_b)
        if len(self.a) != len(self.b):
            raise ValueError("Both materials must use the same temperature edges")
        self.r0 = F(sum(masses_a)) / F(sum(masses_b))

    def at(self, rho):
        """Interpolate linearly within the relevant bin, in exact arithmetic."""
        rho = F(rho)
        if rho <= 0:
            raise ValueError("rho must be positive")

        def at_target(target):
            lo, hi = 0, len(self.a) - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if self.a[mid] + rho * self.b[mid] <= target:
                    lo = mid
                else:
                    hi = mid
            da = self.a[hi] - self.a[lo]
            db = self.b[hi] - self.b[lo]
            u = (target - self.a[lo] - rho * self.b[lo]) / (da + rho*db)
            return self.b[lo] + u * db

        return at_target(1) / (1 - at_target(rho))

    def events(self):
        events = set()
        for a, b in zip(self.a[1:-1], self.b[1:-1]):
            events.update(((1-a)/b, a/(1-b)))
        return sorted(events)

    def optimum(self):
        # Both compact endpoints have limiting ratio 1. A None geometry means
        # that a single-material limit suffices to realize the supremum.
        best_r, best = None, F(1)
        for rho in self.events():
            ratio = self.at(rho)
            if ratio > best:
                best_r, best = self.r0 * rho, ratio
        return best_r, best


def envelope(r0_value, rho):
    k = max(rho, 1/rho)
    return max(r0_value/k, r0_value/(1+r0_value)), min(k*r0_value, 1+r0_value)


def sharp_witness(r0_value, rho, fraction, upper=True):
    """Construct a positive four-bin pair within a fraction of the endpoint.

    Here r0_value denotes the rectification R0, not the matched geometry r0.
    rho > 1. Each of the four temperature bins has positive width.
    """
    if rho <= 1 or not 0 < fraction < 1:
        raise ValueError("Requires rho > 1 and a strictly interior fraction")
    z = r0_value / (1 + r0_value)
    x_lo, x_hi = z/rho, min(z, 1/rho)
    y_lo, y_hi = (1-z)/rho, min(1-z, 1/rho)
    if upper:
        x = x_hi - fraction * (x_hi - x_lo)
        y = y_lo + fraction * (y_hi - y_lo)
    else:
        x = x_lo + fraction * (x_hi - x_lo)
        y = y_hi - fraction * (y_hi - y_lo)
    a = [0, 1-rho*x, 1-z, rho*y, 1]
    b = [0, x, z, 1-y, 1]
    table = RationalTable([v-u for u,v in zip(a, a[1:])],
                          [v-u for u,v in zip(b, b[1:])])
    assert table.at(1) == r0_value and table.at(rho) == x/y
    return table


def rational_checks(seed=20261126, cases=512):
    rng = random.Random(seed)
    tests = 0
    for _ in range(cases):
        n = rng.randint(3,9)
        table = RationalTable([rng.randint(1,99) for _ in range(n)],
                              [rng.randint(1,99) for _ in range(n)])
        r0_value = table.at(1)
        events = table.events()
        extra = {F(1,7), F(1), F(7)}
        extra.update((x+y)/2 for x,y in zip(events, events[1:]))
        points = set(events) | extra
        for rho in points:
            lo, hi = envelope(r0_value, rho)
            assert lo <= table.at(rho) <= hi
        _, opt = table.optimum()
        assert all(table.at(rho) <= opt for rho in extra)
        tests += len(points)
    # Constant conductivity ratio and a plateau of optima.
    control = RationalTable([1,2,3], [2,4,6])
    assert control.optimum()[1] == 1
    case = RationalTable([1,49,1,49], [33,17,33,17])
    assert case.at(1) == 1 and case.optimum() == (F(3), F(33,17))
    for r0_value in [F(1,4), F(1), F(7,3)]:
        for rho in [F(6,5), F(3), F(8)]:
            lower_bound, upper_bound = envelope(r0_value, rho)
            for upper in (False, True):
                vals = [sharp_witness(r0_value, rho, F(1,10**j), upper).at(rho)
                        for j in [1,2,4,7]]
                if upper:
                    assert all(v<w for v,w in zip(vals, vals[1:])) and vals[-1] < upper_bound
                else:
                    assert all(v>w for v,w in zip(vals, vals[1:])) and vals[-1] > lower_bound
    # Independent exact-pair comparison for the fixed half-integral class.
    # A balanced extreme profile simultaneously minimizes a and maximizes b.
    c = F(3, 10)
    n_half = 6
    square_sign = ([1] * 3 + [-1] * 3) * 2
    square = RationalTable([1-3*c*w for w in square_sign],
                           [1+c*w for w in square_sign])
    def constrained_half(amplitude):
        values = [F(rng.randint(-100, 100)) for _ in range(n_half)]
        mean = sum(values)/n_half
        centered = [v-mean for v in values]
        norm = max(max(abs(v) for v in centered), F(1))
        return [1 + amplitude*v/norm for v in centered]
    comparisons = 0
    for _ in range(128):
        sample = RationalTable(constrained_half(3*c) + constrained_half(3*c),
                               constrained_half(c) + constrained_half(c))
        assert sample.r0 == square.r0 == 1 and sample.at(1) == 1
        geometries = set(sample.events()) | set(square.events()) | {F(27,10), F(3), F(33,10)}
        for rho in geometries:
            assert sample.at(rho) <= square.at(rho)
        comparisons += len(geometries)
    return {"seed":seed,"tables":cases,"envelope_comparisons":tests,
            "dominance_tables":128,"dominance_comparisons":comparisons,
            "synthetic_fraction":{"r":"3","R":"33/17"}}
