"""Exhaustive small-instance verification of source-path deletion on planar DAGs.

Requires Python 3.10+ and no dependencies. Every arc respects the vertex order.
Through five vertices the only nonplanar simple underlying graph is K5.
The residual is enumerated directly, independent of the tree-decomposition DP.
"""

from collections import deque
from itertools import combinations


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def graphs(n):
    possible = list(combinations(range(n), 2))
    for graph in range(1 << len(possible)):
        if n == 5 and graph.bit_count() == 10:
            continue
        pred = [0] * n
        for j in bits(graph):
            i, y = possible[j]
            pred[y] |= 1 << i
        yield pred


def graph_layers(pred, first_root=0):
    n = len(pred)
    adj = [p for p in pred]
    for v, p in enumerate(pred):
        for i in bits(p):
            adj[i] |= 1 << v
    layers = [-1] * n
    for root in [first_root, *range(n)]:
        if layers[root] >= 0:
            continue
        layers[root] = 0
        queue = deque([root])
        while queue:
            v = queue.popleft()
            for i in bits(adj[v]):
                if layers[i] < 0:
                    layers[i] = 1 + layers[v]
                    queue.append(i)
    return layers


def source_paths(pred):
    paths = []
    for v, parents in enumerate(pred):
        previous = min((paths[p] for p in bits(parents)),
                       key=int.bit_count, default=0)
        paths.append(previous | (1 << v))
    return paths


def band_paths(pred, layers, radius):
    chosen = [0] * len(pred)
    for center in set(layers):
        reachable = [0] * len(pred)
        for v, parents in enumerate(pred):
            if abs(layers[v] - center) > radius:
                continue
            parent_path = next((reachable[u] for u in bits(parents) if reachable[u]), 0)
            if not parents or parent_path:
                reachable[v] = parent_path | (1 << v)
                if layers[v] == center:
                    chosen[v] = reachable[v]
    return chosen


def singleton_closure(pred, vertex):
    mask = 1 << vertex
    for v, parents in enumerate(pred):
        if parents and not parents & ~mask:
            mask |= 1 << v
    return mask


def direct_solutions(pred):
    return {mask for mask in range(1 << len(pred))
            if all(not parents or mask & (1 << v) or parents & ~mask
                   for v, parents in enumerate(pred))}


def compact_residual(pred, deleted, disable=True):
    survivors = [v for v in range(len(pred)) if not deleted & (1 << v)]
    remapped = []
    for v in survivors:
        p = pred[v]
        if disable and p & deleted:
            remapped.append(0)
        else:
            remapped.append(sum(1 << j for j, w in enumerate(survivors) if p & (1 << w)))
    return {sum(1 << survivors[i] for i in bits(mask))
            for mask in direct_solutions(remapped)}


def opt_curve(values, total):
    result = []
    best = 0
    for cap in range(total + 1):
        if cap in values:
            best = cap
        result.append(best)
    return result


def small_planar_dags():
    num_graphs = families = shifts = budget_tests = projection_tests = 0
    for n in range(1, 6):
        for pred in graphs(n):
            num_graphs += 1
            paths = source_paths(pred)
            layers = graph_layers(pred)
            diameter = max(p.bit_count() for p in paths) - 1
            solutions = direct_solutions(pred)
            weights = [1 + (5 * v + 2 * p.bit_count()) % 7 for v, p in enumerate(pred)]
            w = [sum(weights[i] for i in bits(s)) for s in range(1 << n)]
            optimum = opt_curve({w[s] for s in solutions}, sum(weights))
            for q in sorted({1, 2, 2 * diameter + 2, 4 * diameter + 3}):
                families += 1
                hit = [0] * n
                union_weights = set()
                for residue in range(q):
                    shifts += 1
                    deleted = 0
                    for v, layer in enumerate(layers):
                        if layer % q == residue:
                            deleted |= paths[v]
                    for v in bits(deleted):
                        hit[v] += 1
                        assert not pred[v] or pred[v] & deleted
                    residual = compact_residual(pred, deleted)
                    assert residual == {s for s in solutions if not s & deleted}
                    assert all((s & ~deleted) in residual for s in solutions)
                    projection_tests += len(solutions)
                    union_weights.update(w[s] for s in residual)
                assert max(hit) <= min(q, 2 * diameter + 1)
                found = opt_curve(union_weights, sum(weights))
                for exact, approximate in zip(optimum, found):
                    assert approximate <= exact
                    assert q * approximate >= (q - 2 * diameter - 1) * exact
                    budget_tests += 1
    print("Planar order-respecting DAGs / layer-modulus families / shifts / projected solutions / weighted capacity tests:",
          num_graphs, families, shifts, projection_tests, budget_tests)


def witness_checks():
    # Two parents of y. Omitting x deactivates the original constraint at y.
    pred = [0, 0, 3]
    assert 2 in compact_residual(pred, 1)
    assert 2 not in compact_residual(pred, 1, disable=False)

    # A fan has d=1 even when its longest directed path has arbitrarily many arcs.
    n = 32
    fan = [0] + [1 | (1 << (v - 1)) for v in range(1, n)]
    assert max(m.bit_count() for m in source_paths(fan)) == 2
    assert all(fan[v] & (1 << (v - 1)) for v in range(1, n))
    print("Disabled-head counterexample and 32-vertex planar fan checked.")


def grid_example():
    for side in (3, 5, 8, 16):
        # In zero-based indexing, even rows send arcs to their adjacent odd rows.
        vertices = [(row, col) for parity in (0, 1) for row in range(parity, side, 2)
                    for col in range(side)]
        number = {v: i for i, v in enumerate(vertices)}
        z = len(vertices)
        pred = [0] * (z + 1)
        for v, (row, col) in enumerate(vertices):
            if col:
                pred[v] |= 1 << number[row, col - 1]
            if row % 2:
                for adjacent in (row - 1, row + 1):
                    if adjacent < side:
                        pred[v] |= 1 << number[adjacent, col]
            if row == 0:
                pred[z] |= 1 << v
        layers = graph_layers(pred, first_root=z)
        assert all(layers[v] == row + 1 for v, (row, col) in enumerate(vertices))
        assert all(band_paths(pred, layers, 1)) and not all(band_paths(pred, layers, 0))
        assert source_paths(pred)[number[0, side - 1]].bit_count() - 1 == side - 1
    print("Four planar oriented grids checked: band radius 1 and unbounded-family source distance.")


def weighted_band_check():
    # epsilon=1/2, q=4(2s+1), scaling unit P/(4n). Direct enumeration checks
    # the rounded optimization independently of any tree-decomposition transitions.
    graphs_checked = capacity_checks = 0
    for n in range(1, 6):
        for pred in graphs(n):
            graphs_checked += 1
            layers = graph_layers(pred)
            for s in range(n):
                paths = band_paths(pred, layers, s)
                if all(paths):
                    break
            else:
                raise AssertionError("All vertices must be reachable from a source")
            for v, path in enumerate(paths):
                assert path & (1 << v)
                assert all(not pred[x] or pred[x] & path for x in bits(path))
                assert all(abs(layers[x] - layers[v]) <= s for x in bits(path))
            q = 4 * (2 * s + 1)
            deletions = [0] * q
            for v, path in enumerate(paths):
                deletions[layers[v] % q] |= path
            assert all(sum(bool(d & (1 << v)) for d in deletions) <= 2 * s + 1
                       for v in range(n))
            solutions = direct_solutions(pred)
            residuals = [compact_residual(pred, d) for d in set(deletions)]
            profits = [((41 * (v + 1) + 19 * pred[v]) % 101) for v in range(n)]
            costs = [(7 * v + 11 * pred[v]) % 5 for v in range(n)]
            c = [sum(costs[i] for i in bits(mask)) for mask in range(1 << n)]
            p = [sum(profits[i] for i in bits(mask)) for mask in range(1 << n)]
            closure_costs = [c[singleton_closure(pred, v)] for v in range(n)]
            assert all(closure_costs[v] == min(c[x] for x in solutions if x & (1 << v))
                       for v in range(n))
            for cap in range(1 + sum(costs)):
                cap_eligible = [v for v in range(n) if closure_costs[v] <= cap]
                scale_numerator = max((profits[v] for v in cap_eligible), default=0)
                optimum = max(p[x] for x in solutions if c[x] <= cap)
                if not scale_numerator:
                    assert optimum == 0
                else:
                    assert scale_numerator <= optimum
                    rounded = [4 * n * price // scale_numerator for price in profits]
                    pr = [sum(rounded[i] for i in bits(x)) for x in range(1 << n)]
                    # Among tied rounded optima, deliberately take the worst true profit.
                    picked = [max((pr[x], -p[x]) for x in family if c[x] <= cap) for family in residuals]
                    assert 2 * max(-neg_p for _, neg_p in picked) >= optimum
                capacity_checks += 1
    print("Independent-cost, independent-profit band tests (graphs / capacities):",
          graphs_checked, capacity_checks)


if __name__ == "__main__":
    small_planar_dags()
    witness_checks()
    grid_example()
    weighted_band_check()
