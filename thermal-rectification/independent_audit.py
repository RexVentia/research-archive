"""Exact checks of the constant-performance design, without the study's solvers."""
from fractions import Fraction as F


def capped_table(c, low, high):
    """Cumulative masses at every change of the physical conductivity."""
    knots = {F(0), F(1, 2), F(1)}
    for left, height in ((F(0), low), (F(1, 2), high)):
        knots.update((left + height / c, left + F(1, 2) - height / c))
    table = []
    for x in sorted(knots):
        h = min(c * min(x, abs(x - F(1, 2)), 1 - x),
                low if x < F(1, 2) else high)
        table.append((x - 3*h, x + h))
    assert table[0] == (0, 0) and table[-1] == (1, 1)
    assert (F(1, 2), F(1, 2)) in table
    return table


def heat_ratio(table, r):
    """Solve the two unnormalized layer balances by a direct linear scan."""
    total_a, total_b = table[-1]

    def cold_b_mass(target):
        for (a0, b0), (a1, b1) in zip(table, table[1:]):
            lower, upper = a0 + r*b0, a1 + r*b1
            if lower <= target <= upper:
                blend = (target - lower) / (upper - lower)
                return b0 + blend * (b1 - b0)
        raise ArithmeticError("Interface outside temperature range")

    forward = cold_b_mass(total_a)
    reverse = total_b - cold_b_mass(r * total_b)
    return forward / reverse


def event_lengths(table):
    total_a, total_b = table[-1]
    return {ratio for a, b in table[1:-1]
            for ratio in ((total_a - a) / b, a / (total_b - b))}


def tolerance_checks():
    rows = []
    for c in (F(1, 10), F(1, 4), F(3, 10)):
        square = capped_table(c, c / 4, c / 4)
        for left, right in ((F(27, 10), F(33, 10)), (F(29, 10), F(19, 5)),
                            (F(13, 5), F(7, 2)), (F(3), F(4)), (F(21, 10), F(3))):
            eta = max(abs(3-r) / (1+r) for r in (left, right))
            lo = c * (1-eta) / (4 * (1+c*eta))
            hi = c * (1-eta) / (4 * (1-c*eta))
            predicted = (1+c) * (1-c*eta) / ((1-c) * (1+c*eta))
            design = capped_table(c, lo, hi)
            events = event_lengths(design) | event_lengths(square)
            breaks = sorted({left, right, F(3)} | {r for r in events if left < r < right})
            points = set(breaks)
            points.update((a+b) / 2 for a, b in zip(breaks, breaks[1:]))
            points.update(left + (right-left)*j/16 for j in range(17))
            for r in points:
                assert heat_ratio(design, r) == predicted
                assert heat_ratio(square, r) >= predicted
            assert min(heat_ratio(square, left), heat_ratio(square, right)) == predicted
            # The same manufactured design stays flat up to both e(r)=eta roots.
            for edge in ((3-eta)/(1+eta), (3+eta)/(1-eta)):
                assert heat_ratio(design, edge) == heat_ratio(square, edge) == predicted
            rows.append(dict(c=str(c), r_min=str(left), r_max=str(right), eta=str(eta),
                             H_low=str(lo), H_high=str(hi), R_exact=str(predicted),
                             checked_lengths=len(points)))
    return rows


def quartic_check():
    """Enclose the matched temperature and ratio for the smooth positive-baseline example."""
    def h(t):
        u = 1 - F(16, 3) * t * (1-t)
        return (1-u*u) / 40

    p, q, r = F(1, 4), F(3, 4), F(3)
    a = lambda t: t-3*h(t)
    b = lambda t: t+h(t)
    assert a(p)+r*b(p) == 1 and a(q)+r*b(q) == r
    assert b(p)/(1-b(q)) == F(11, 9)
    lo, hi = F(1, 2), F(21, 40)
    for _ in range(72):
        mid = (lo+hi)/2
        if mid-h(mid) < F(1, 2):
            lo = mid
        else:
            hi = mid
    # At the match h(m)=m-1/2; the following map is strictly increasing.
    matched = lambda t: (1+4*(t-F(1, 2))) / (1-4*(t-F(1, 2)))
    assert 1 < matched(lo) < matched(hi) < F(11, 9)
    return dict(bisections=72, matched_temperature_lower=str(lo),
                matched_temperature_upper=str(hi), matched_R_lower=str(matched(lo)),
                matched_R_upper=str(matched(hi)), matched_R_approx=float(matched(lo)),
                R_at_3="11/9")
