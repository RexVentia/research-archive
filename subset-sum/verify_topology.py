"""Enumerate all labeled finite topologies through order six, in standard Python.

A set partition gives the indistinguishable classes. Its blocks are labeled by
increasing least element. Enumerating every partial order on those labels gives
each preorder exactly once. The tests use the three-term inequality throughout.
"""

from collections import Counter
from functools import cache
from math import comb


def ideal_masks(strict_predecessors):
    """All ideals of a transitively closed strict partial order."""
    rules = [(1 << u, p) for u, p in enumerate(strict_predecessors) if p]
    return [s for s in range(1 << len(strict_predecessors))
            if all(not (s & bit) or s & p == p for bit, p in rules)]


@cache
def labeled_orders(n):
    if n == 0:
        return [()]
    new_point = 1 << (n - 1)
    old_points = new_point - 1
    orders = []
    for order in labeled_orders(n - 1):
        ideals = ideal_masks(order)
        for middle_and_lower in ideals:
            upper = old_points ^ middle_and_lower
            permitted_lower = middle_and_lower
            for i, previous in enumerate(order):
                if upper & (1 << i):
                    permitted_lower &= previous
            for lower in ideals:
                if lower & ~permitted_lower:
                    continue
                extended = tuple(previous | new_point if upper & (1 << i) else previous
                                 for i, previous in enumerate(order))
                orders.append(extended + (lower,))
    return orders


def partition_weights(n):
    """Sizes of canonically ordered classes, with multiplicity of partitions."""
    counts = Counter()

    def append_point(sizes, remaining):
        if not remaining:
            counts[tuple(sizes)] += 1
            return
        for i in range(len(sizes)):
            sizes[i] += 1
            append_point(sizes, remaining - 1)
            sizes[i] -= 1
        append_point(sizes + [1], remaining - 1)

    append_point([], n)
    return counts


def subset_weights(weights):
    totals = [0]
    for w in weights:
        totals += [v + w for v in totals]
    return totals


def log_concave(a):
    return all(v * v >= u * w for u, v, w in zip(a, a[1:], a[2:]))


def audit(n):
    total = largest = extremizers = 0
    polynomials = Counter()
    by_length = {}
    for weights, multiplicity in partition_weights(n).items():
        by_length.setdefault(len(weights), []).append((subset_weights(weights), multiplicity))
    for quotient_order, partitions in by_length.items():
        for order in labeled_orders(quotient_order):
            ideals = ideal_masks(order)
            for sums, multiplicity in partitions:
                total += multiplicity
                if len(ideals) < largest:
                    continue
                coefficient = [0] * (n + 1)
                for mask in ideals:
                    coefficient[sums[mask]] += 1
                if log_concave(coefficient):
                    continue
                if len(ideals) > largest:
                    largest = len(ideals)
                    extremizers = 0
                    polynomials.clear()
                extremizers += multiplicity
                polynomials[tuple(coefficient)] += multiplicity
    return total, largest, extremizers, polynomials


def star_coefficients(n, leaves):
    isolated = n - 1 - leaves
    return [(comb(isolated, k) if k <= isolated else 0)
            + (comb(n - 1, k - 1) if k else 0) for k in range(n + 1)]


if __name__ == "__main__":
    for leaves in range(1, 5):
        coefficients = star_coefficients(6, leaves)
        assert log_concave(coefficients) == (leaves <= 3)
        print("six points, leaves", leaves, coefficients)
    assert log_concave(star_coefficients(7, 4))
    for n in range(1, 7):
        total, largest, extremizers, polynomials = audit(n)
        print("points, labeled topologies, largest failing size, attaining count:",
              n, total, largest, extremizers, flush=True)
        if n == 6:
            assert (total, largest, extremizers) == (209527, 34, 60)
            example = tuple(star_coefficients(6, 4))
            assert polynomials == {example: 30, example[::-1]: 30}
