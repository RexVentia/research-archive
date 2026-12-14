"""Checks and reference algorithms for the extended star-reduction SSGW paper.

Run with Python 3.10 or later, with assertions enabled. No dependencies.
Shortcuts are input masks, one mask per output, in input--center--output order.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, gcd, log
from random import Random


def subtotal_table(weights):
    totals = [0]
    for w in weights:
        totals += [x + w for x in totals]
    return totals


def closed_masks(n, shortcuts):
    """Exhaustive definition-based oracle: consult every direct predecessor."""
    parents = [0] * n + [(1 << n) - 1] + [m | (1 << n) for m in shortcuts]
    rules = [(1 << v, p) for v, p in enumerate(parents) if p]
    return [s for s in range(1 << len(parents))
            if all(s & vertex or s & pred != pred for vertex, pred in rules)]


def optional_bits(values, initial=1):
    result = initial
    for value in values:
        result |= result << value
    return result


def off_bits(inputs, outputs):
    """Bit t represents a reachable leaf total t while the center is absent."""
    all_value, missed = 0, 0
    for value in inputs:
        missed = missed | (missed << value) | (1 << all_value)
        all_value += value
    return optional_bits(outputs, missed if inputs else 1)


def index_sets(length, limit):
    for size in range(min(length, limit) + 1):
        yield from combinations(range(length), size)


def bounded_spectra(inputs, outputs, shortcuts):
    """Return gcd and two bitsets for normalized leaf totals (center off/on).

    The center's possibly very large weight need never index a table.
    """
    unit = gcd(*inputs, *outputs) or 1
    inputs = [v // unit for v in inputs]
    outputs = [v // unit for v in outputs]
    width = max([1, *inputs, *outputs])
    small = width - 1
    on = 0

    # Enumerate the inputs that are selected. All non-forced outputs are free.
    for chosen in index_sets(len(inputs), small):
        x = sum(1 << i for i in chosen)
        base = sum(inputs[i] for i in chosen)
        free = []
        for w, parents in zip(outputs, shortcuts):
            if parents & x == parents:
                base += w
            else:
                free.append(w)
        on |= optional_bits(free) << base

    # Enumerate the omitted outputs. Every such output needs an omitted parent.
    for blocked in index_sets(len(outputs), small):
        if any(shortcuts[j] == 0 for j in blocked):
            continue
        all_blocked = (1 << len(blocked)) - 1
        covered = {0: 1}
        for i, w in enumerate(inputs):
            hits = sum(1 << j for j, y in enumerate(blocked) if shortcuts[y] & (1 << i))
            nxt = {}
            for mask, bits in covered.items():
                nxt[mask] = nxt.get(mask, 0) | (bits << w)
                other = mask | hits
                nxt[other] = nxt.get(other, 0) | bits
            covered = nxt
        selected_outputs = sum(outputs) - sum(outputs[j] for j in blocked)
        on |= covered.get(all_blocked, 0) << selected_outputs
    return unit, off_bits(inputs, outputs), on


def values(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def spectrum_as_set(encoded, center):
    unit, off, on = encoded
    return {unit * v for v in values(off)} | {center + unit * v for v in values(on)}


def compact(candidates, capacity, denominator):
    ordered = sorted({s for s in candidates if s <= capacity})
    if denominator is None:
        return ordered
    kept = []
    for s in ordered:
        if not kept or s * denominator > kept[-1] * (denominator + 1):
            kept.append(s)
    return kept


def off_list(inputs, outputs, capacity, denominator):
    all_value, missed = 0, []
    for w in inputs:
        missed = compact([all_value, *missed, *(s + w for s in missed)], capacity, denominator)
        all_value += w
    sums = missed if inputs else [0]
    for w in outputs:
        sums = compact([*sums, *(s + w for s in sums)], capacity, denominator)
    return sums


def arity_one_opt(inputs, center, outputs, shortcuts, capacity, epsilon=None):
    """Exact list DP, or the trimmed FPTAS if a rational epsilon is supplied."""
    n = len(inputs) + 1 + len(outputs)
    den = None if epsilon is None else ceil(2 * (n + 1) / epsilon)
    off = off_list(inputs, outputs, capacity, den)
    initial = center
    groups = [[] for _ in inputs]
    for w, s in zip(outputs, shortcuts):
        if not s:
            initial += w
        else:
            assert s.bit_count() == 1
            groups[s.bit_length() - 1].append(w)
    on = [initial] if initial <= capacity else []
    for w, group in zip(inputs, groups):
        branch = on
        for leaf in group:
            branch = compact([*branch, *(s + leaf for s in branch)], capacity, den)
        cost = w + sum(group)
        on = compact([*branch, *(s + cost for s in on)], capacity, den)
    return max([0, *off, *on])


def half_approx(inputs, center, outputs, shortcuts, capacity):
    """Linear-time algorithm under the paper's convention 1 <= w(v) <= C."""
    assert max([center, *inputs, *outputs]) <= capacity
    total = sum(inputs) + center + sum(outputs)
    if total <= capacity:
        return total
    leaves = list(inputs) + list(outputs)
    if inputs:
        del leaves[inputs.index(min(inputs))]
    leaf_sum = sum(leaves)
    if leaf_sum > capacity:
        largest = max(leaves)
        if 2 * largest >= capacity:
            return largest
        prefix = 0
        for w in leaves:
            prefix += w
            if 2 * prefix >= capacity:
                return prefix
    base = center + sum(v for v, s in zip(outputs, shortcuts) if not s)
    return max(leaf_sum, base if base <= capacity else 0)


def small_center_scheme(inputs, center, outputs, shortcuts, capacity, epsilon):
    """PTAS for a bounded ratio of center weight to the lightest leaf weight."""
    n = len(inputs) + 1 + len(outputs)
    weights = [*inputs, center, *outputs]
    if sum(weights) <= capacity:
        return sum(weights)
    den = ceil(4 * (n + 1) / epsilon)
    best = max(off_list(inputs, outputs, capacity, den), default=0)
    if center > capacity:
        return best
    lightest = min([*inputs, *outputs], default=1)
    limit = min(n - 1, int(2 * center / (lightest * epsilon)))
    leaf_indices = [v for v in range(n) if v != len(inputs)]
    for subset in index_sets(n - 1, limit):
        chosen = {leaf_indices[v] for v in subset}
        current = center + sum(weights[v] for v in chosen)
        if current <= best or current > capacity:
            continue
        x = sum(1 << i for i in range(len(inputs)) if i in chosen)
        if all(p & x != p or len(inputs) + 1 + j in chosen
               for j, p in enumerate(shortcuts)):
            best = current
    return best


def all_shapes(n):
    for inputs in range(n):
        for shortcuts in product(range(1 << inputs), repeat=n - inputs - 1):
            yield inputs, shortcuts


def all_graphs(n):
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield [(1 << u) | (1 << v) for j, (u, v) in enumerate(pairs) if mask & (1 << j)]


def feasible_draw(inputs, shortcuts, k, rng):
    """A uniform k-subset proposal, tested from its direct predecessor sets."""
    n = inputs + 1 + len(shortcuts)
    chosen = sum(1 << i for i in rng.sample(range(n), k))
    x = chosen & ((1 << inputs) - 1)
    if not chosen & (1 << inputs):
        return chosen if not inputs or x != (1 << inputs) - 1 else None
    if any(p & x == p and not chosen & (1 << (inputs + 1 + j))
           for j, p in enumerate(shortcuts)):
        return None
    return chosen


def uniform_solution(inputs, shortcuts, k, rng):
    n = inputs + 1 + len(shortcuts)
    if not 0 <= k <= n:
        raise ValueError("cardinality out of range")
    if k == n:
        return (1 << n) - 1
    if n - k == 1:
        omitted_source = rng.randrange(inputs) if inputs else 0
        return ((1 << n) - 1) ^ (1 << omitted_source)
    while True:
        proposal = feasible_draw(inputs, shortcuts, k, rng)
        if proposal is not None:
            return proposal


def estimate_rank_count(inputs, shortcuts, k, epsilon, delta, rng):
    n = inputs + 1 + len(shortcuts)
    if not (0 <= k <= n and 0 < epsilon < 1 and 0 < delta < 1):
        raise ValueError("require 0 <= k <= N and 0 < epsilon, delta < 1")
    h = n - k
    if h == 0:
        return 1
    if h == 1:
        return max(1, inputs)
    lower = comb(h, 2) / comb(n, 2)
    rounds = ceil(3 * log(2 / delta) / (lower * epsilon**2))
    hits = sum(feasible_draw(inputs, shortcuts, k, rng) is not None for _ in range(rounds))
    return Fraction(comb(n, k) * hits, rounds)


def test_reductions():
    graphs = targets = minimum_center_targets = direct_clone_counts = 0
    for n in range(1, 6):
        for edges in all_graphs(n):
            graphs += 1
            m = len(edges)
            histogram = Counter()
            for s in closed_masks(n, edges):
                histogram[(s & ((1 << n) - 1)).bit_count(),
                          (s >> n) & 1, (s >> (n + 1)).bit_count()] += 1
            indep = Counter(x.bit_count() for x in range(1 << n)
                            if all(x & e != e for e in edges))
            alpha = max(indep)
            assert max(i + z * 3 * n + j * (2 * n + 1) for i, z, j in histogram
                       if i + z * 3 * n + j * (2 * n + 1) <= 4 * n) == 3 * n + alpha
            for k in range(1, n + 1):
                targets += 1
                b = 2 * k + 3
                instances = [(2, 3, 2 * k + 2, 2 * k + 3),
                             (b, b + 1, b + 2, (k + 1) * b + 1)]
                if k >= 2:
                    instances.append((3, 1, 3 * k - 1, 3 * k + 1))
                    minimum_center_targets += 1
                for a, c, b_out, cap in instances:
                    exact = sum(num for (i, z, j), num in histogram.items()
                                if i * a + z * c + j * b_out == cap)
                    assert exact == indep[k]

            # Count on an explicitly cloned graph by branching on inputs,
            # and additionally by checking every vertex subset through n=3.
            clones = [e for e in edges for _ in range(n + 1)]
            base = 1 << (n + 1)
            off = ((1 << n) - 1) << len(clones)
            on = sum(1 << sum(e & x != e for e in clones) for x in range(1 << n))
            if n <= 3:
                assert len(closed_masks(n, clones)) == off + on
                direct_clone_counts += 1
            assert on // (base ** m) == sum(indep.values())
    print("Graphs / parity and consecutive targets / center-one targets / brute clone graphs:",
          graphs, targets, minimum_center_targets, direct_clone_counts)


def test_arithmetic():
    cases = 0
    for w in range(1, 7):
        multisets = list(combinations_with_replacement(range(1, w + 1), w))
        bitsets = [optional_bits(v) & ~1 for v in multisets]
        for i, a in enumerate(bitsets):
            for b in bitsets[i:]:
                assert a & b
                cases += 1
    print("Pairs of bounded multisets:", cases)


def test_small_stars():
    rng = Random(20261126)
    shapes = strata = weight_tests = half_cases = one_cases = center_cases = complements = 0
    for n in range(1, 8):
        for r, shortcuts in all_shapes(n):
            shapes += 1
            closed = closed_masks(r, shortcuts)
            out_neighbours = [0] * r + [(1 << r) - 1] + [p | (1 << r) for p in shortcuts]
            full = (1 << n) - 1
            viable = {t for t in range(1 << n)
                      if all(not (t & (1 << v)) or not neighbours or t & neighbours
                             for v, neighbours in enumerate(out_neighbours))}
            assert viable == {full ^ s for s in closed}
            complements += 1 << n
            counts = Counter(s.bit_count() for s in closed)
            for k in range(n + 1):
                h = n - k
                assert counts[k]
                if h >= 2:
                    assert counts[k] * comb(n, 2) >= comb(h, 2) * comb(n, k)
                strata += 1
            # One homogeneous, one small-alphabet and one heterogeneous assignment.
            assignments = [(1,) * n, tuple(1 + (j % 3) for j in range(n)),
                           tuple(rng.randint(1, 16) for _ in range(n))]
            for weights in assignments:
                a, c, b = weights[:r], weights[r], weights[r + 1:]
                sums = subtotal_table(weights)
                exact = {sums[s] for s in closed}
                assert spectrum_as_set(bounded_spectra(a, b, shortcuts), c) == exact
                weight_tests += 1
                for cap in range(max(weights), sum(weights) + 1):
                    optimum = max(s for s in exact if s <= cap)
                    candidate = half_approx(a, c, b, shortcuts, cap)
                    assert candidate in exact and candidate <= cap and 2 * candidate >= optimum
                    half_cases += 1
                cap = rng.randint(max(weights), sum(weights))
                optimum = max(s for s in exact if s <= cap)
                eps = Fraction(1, 3)
                if all(p.bit_count() <= 1 for p in shortcuts):
                    assert arity_one_opt(a, c, b, shortcuts, cap) == optimum
                    approx = arity_one_opt(a, c, b, shortcuts, cap, eps)
                    assert approx in exact and (1 - eps) * optimum <= approx <= optimum
                    one_cases += 1
                val = small_center_scheme(a, c, b, shortcuts, cap, eps)
                assert val in exact and (1 - eps) * optimum <= val <= optimum
                center_cases += 1
    # A disjoint center scale and exact worst cases for two elementary bounds.
    assert spectrum_as_set(bounded_spectra([6], [9], [1]), 10**60) == {
        0, 9, 10**60, 10**60 + 9, 10**60 + 15}
    assert half_approx([1], 8, [8], [1], 16) == 8
    for n in range(3, 13):
        assert sum(s.bit_count() == n - 2 for s in closed_masks(1, [0] * (n - 2))) == 1
    print("Stars / cardinality strata / weight assignments / half-approx budgets /",
          "arity-one DP and FPTAS / small-center PTAS:", shapes, strata, weight_tests,
          half_cases, one_cases, center_cases)
    print("Direct checks of the reversed one-neighbour complement correspondence:", complements)


def test_trimming():
    rng = Random(478223)
    eps = Fraction(1, 4)
    strict = 0
    for _ in range(48):
        r, m = 12, 18
        a = [rng.randrange(1, 250) for _ in range(r)]
        b = [rng.randrange(1, 250) for _ in range(m)]
        c = rng.randrange(1, 250)
        extras = [rng.choice([0, *(1 << i for i in range(r))]) for _ in range(m)]
        capacity = rng.randrange(400, sum(a) + sum(b))
        exact = arity_one_opt(a, c, b, extras, capacity)
        approximate = arity_one_opt(a, c, b, extras, capacity, eps)
        assert (1 - eps) * exact <= approximate <= exact
        strict += approximate < exact
    assert strict
    print("Arity-one instances with 31 items / strictly inexact trimmed solutions:", 48, strict)


def test_sampler():
    rng = Random(20031207)
    draws = 0
    for r, shortcuts in [(0, ()), (0, (0, 0)), (1, (0, 0)), (2, (0, 1, 3))]:
        direct = set(closed_masks(r, shortcuts))
        n = r + 1 + len(shortcuts)
        for k in range(n + 1):
            for _ in range(40):
                sample = uniform_solution(r, shortcuts, k, rng)
                assert sample in direct and sample.bit_count() == k
                draws += 1
    assert estimate_rank_count(1, (0, 0), 3, .1, .05, rng) == 1
    assert estimate_rank_count(2, (0, 1, 3), 6, .1, .05, rng) == 1
    print("Feasibility and cardinality checks on uniform-sampler outputs:", draws)


if __name__ == "__main__":
    test_arithmetic()
    test_reductions()
    test_small_stars()
    test_trimming()
    test_sampler()
