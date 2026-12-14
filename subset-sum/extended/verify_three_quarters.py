"""The deterministic 3/4 algorithm, its certificates, and independent checks.

Run python3 verify_three_quarters.py (standard library, Python 3.10+).
Inputs have indices 0,...,r-1, followed by the center and the outputs.
shortcuts[j] is the mask of extra input predecessors of output j.
"""

from fractions import Fraction
from itertools import combinations, product
from random import Random


def small_groups(items, k):
    for size in range(min(k, len(items)) + 1):
        yield from combinations(items, size)


def threshold_pack(weights, capacity, mandatory, optional):
    """Return (weight, chosen_mask), or None for an infeasible mandatory base.

    With OPT denoting this ordinary mandatory-plus-optional subproblem's optimum,
    the returned value is at least min(OPT, 3 capacity / 4).
    """
    base = sum(weights[v] for v in mandatory)
    if base > capacity:
        return None
    base_mask = sum(1 << v for v in mandatory)
    heavy = [v for v in optional if 4 * weights[v] > capacity]
    light = [v for v in optional if 4 * weights[v] <= capacity]
    best = (base, base_mask)
    for group in small_groups(heavy, 3):
        w = base + sum(weights[v] for v in group)
        if w > capacity:
            continue
        chosen = base_mask | sum(1 << v for v in group)
        for v in light:
            if w + weights[v] <= capacity:
                w += weights[v]
                chosen |= 1 << v
        if w > best[0]:
            best = (w, chosen)
    return best


def approximate(weights, r, shortcuts, cap):
    """Polynomial-time deterministic algorithm; returns an actual vertex subset."""
    n = len(weights)
    if not (n == r + 1 + len(shortcuts) and all(0 < w <= cap for w in weights)):
        raise ValueError("positive weights must fit individually")
    if sum(weights) <= cap:
        return sum(weights), (1 << n) - 1
    inputs = tuple(range(r))
    outputs = tuple(range(r+1, n))
    best = (0, 0)

    def add(mandatory, optional):
        nonlocal best
        result = threshold_pack(weights, cap, mandatory, optional)
        if result is not None and result[0] > best[0]:
            best = result

    # A. Center off. A nonempty input side needs at least one missing input.
    for missed in inputs or (None,):
        add((), [i for i in inputs if i != missed] + list(outputs))

    # B. Center on with at most three selected inputs.
    for group in small_groups(inputs, 3):
        x = sum(1 << i for i in group)
        forced, free = [], []
        for y, mask in zip(outputs, shortcuts):
            (forced if mask & x == mask else free).append(y)
        add([r, *group, *forced], free)

    # C. Center on with all outputs, or all except one. Guess an omission witness.
    add([r, *outputs], inputs)
    for omitted, mask in zip(outputs, shortcuts):
        retained = [r, *(j for j in outputs if j != omitted)]
        for i in inputs:
            if mask & (1 << i):
                add(retained, [v for v in inputs if v != i])
    return best


def exact_masks(r, shortcuts):
    """Direct implication check. Does not use the algorithm's three families."""
    n = r + len(shortcuts) + 1
    parents = [0] * r + [(1 << r) - 1] + [(1 << r) | p for p in shortcuts]
    return {s for s in range(1 << n)
            if all(not p or s & p != p or s & (1 << j) for j, p in enumerate(parents))}


def subset_weights(weights):
    totals = [0]
    for w in weights:
        totals += [a+w for a in totals]
    return totals


def check():
    rng = Random(838403)
    structures = assignments = caps = strict = 0
    worst = Fraction(1)
    for n in range(1, 7):
        for r in range(n):
            for shortcuts in product(range(1 << r), repeat=n-r-1):
                structures += 1
                feasible = exact_masks(r, shortcuts)
                for weights in [(1,) * n, tuple(1 + j % 3 for j in range(n)),
                                tuple(rng.randint(1, 25) for _ in range(n))]:
                    assignments += 1
                    sums = subset_weights(weights)
                    attainable = sorted({sums[s] for s in feasible})
                    for cap in range(max(weights), sum(weights)+1):
                        caps += 1
                        optimum = max(v for v in attainable if v <= cap)
                        w, s = approximate(weights, r, shortcuts, cap)
                        assert s in feasible and sums[s] == w and w <= cap
                        assert 4*w >= 3*optimum
                        strict += w < optimum
                        worst = min(worst, Fraction(w, optimum))
    print("all structures through 6 vertices, 3 assignments each:", structures, assignments)
    print("capacities, strict suboptimal results, lowest tested ratio:", caps, strict, worst)

    # Check the unweighted hypergraph identity with a direct SSGW oracle.
    hypergraphs = 0
    for r in range(1, 8):
        for _ in range(50):
            rank = rng.randint(1, r)
            edges = [sum(1 << v for v in g) for g in combinations(range(r), rank)]
            shortcuts = rng.sample(edges, rng.randint(0, min(6, len(edges))))
            weights = [1]*r + [3*r] + [2*r+1]*len(shortcuts)
            alpha = max(s.bit_count() for s in range(1 << r)
                        if not any(s & e == e for e in shortcuts))
            feasible = exact_masks(r, shortcuts)
            sums = subset_weights(weights)
            optimum = max(sums[s] for s in feasible if sums[s] <= 4*r)
            assert optimum == 3*r+alpha
            hypergraphs += 1
    print("hypergraph optimum identities:", hypergraphs)

    for r in [6, 8, 12, 24, 32]:
        full_inputs = (1 << r) - 1
        shortcuts = (full_inputs ^ 1, full_inputs ^ 2)
        weights = [1]*r + [3*r, 2*r+1, 2*r+1]
        w, s = approximate(weights, r, shortcuts, 4*r)
        assert w == 3*r+3
        if r <= 12:
            fs = exact_masks(r, shortcuts)
            sums = subset_weights(weights)
            assert s in fs and max(sums[t] for t in fs if sums[t] <= 4*r) == 4*r-1
        print("tight family n, algorithm weight, optimum:", r, w, 4*r-1)


if __name__ == "__main__":
    check()
