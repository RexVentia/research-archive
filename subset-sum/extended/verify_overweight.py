"""Verify the 1/2 bound when some vertex weights exceed capacity (Python 3.10+)."""

from fractions import Fraction
from itertools import combinations, product

from verify_three_quarters import exact_masks, subset_weights


def approximate(weights, inputs, shortcuts, capacity):
    vertices = range(len(weights))
    if sum(weights) <= capacity:
        return (1 << len(weights)) - 1
    pool = [v for v in vertices if v != inputs and weights[v] <= capacity]
    if inputs and all(weights[i] <= capacity for i in range(inputs)):
        pool.remove(min(range(inputs), key=weights.__getitem__))
    if 2 * sum(weights[v] for v in pool) >= capacity:
        for v in pool:
            if 2 * weights[v] >= capacity:
                return 1 << v
        selected = total = 0
        for v in pool:
            selected |= 1 << v
            total += weights[v]
            if 2 * total >= capacity:
                return selected
    closure = [inputs] + [inputs + 1 + j for j, p in enumerate(shortcuts) if not p]
    closure_value = sum(weights[v] for v in closure)
    if sum(weights[v] for v in pool) < closure_value <= capacity:
        return sum(1 << v for v in closure)
    return sum(1 << v for v in pool)


def check():
    structures = instances = strict = 0
    worst = Fraction(1)
    for n in range(1, 6):
        for r in range(n):
            for shortcuts in product(range(1 << r), repeat=n-r-1):
                structures += 1
                valid = exact_masks(r, shortcuts)
                for weights in product((1, 2, 4), repeat=n):
                    totals = subset_weights(weights)
                    for capacity in range(1, max(weights)):
                        instances += 1
                        optimum = max(totals[s] for s in valid if totals[s] <= capacity)
                        chosen = approximate(weights, r, shortcuts, capacity)
                        value = totals[chosen]
                        assert chosen in valid and value <= capacity and 2 * value >= optimum
                        if optimum:
                            worst = min(worst, Fraction(value, optimum))
                        strict += value < optimum
    print('structures, overweight instances, suboptimal returns, lowest ratio:',
          structures, instances, strict, worst)

    cases = 0
    for n in range(1, 5):
        for rank in range(1, n+1):
            possible = [sum(1 << v for v in edge) for edge in combinations(range(n), rank)]
            for present in range(1 << len(possible)):
                edges = [e for j, e in enumerate(possible) if present & (1 << j)]
                alpha = max(x.bit_count() for x in range(1 << n)
                            if not any(x & e == e for e in edges))
                weights = [1]*n + [n] + [2*n+1]*len(edges)
                totals = subset_weights(weights)
                opt = max(totals[s] for s in exact_masks(n, edges) if totals[s] <= 2*n)
                assert opt == n + alpha
                cases += 1
    print('all labeled rank-specific uniform hypergraphs up to four vertices:', cases)


if __name__ == '__main__':
    check()
