"""Reproduce the two SSGW theorems using only the Python standard library.

Vertices are in topological order. Each predecessor set is an integer bit mask.
Run with Python 3.10+; the default checks every size stated in the paper.
"""

from collections import Counter
from itertools import combinations


def star_instance(inputs, outputs, shortcuts):
    """Build inputs -> center -> outputs, then add the specified shortcuts."""
    center = inputs
    predecessors = [0] * inputs + [(1 << inputs) - 1] + [1 << center] * outputs
    for i, j in shortcuts:
        predecessors[center + 1 + j] |= 1 << i
    return predecessors


def weakly_closed_sets(predecessors):
    """Definition-based oracle, independent of the recognition algorithm."""
    rules = [(1 << v, p) for v, p in enumerate(predecessors) if p]
    for subset in range(1 << len(predecessors)):
        if all(subset & bit or subset & parents != parents for bit, parents in rules):
            yield subset


def closure(predecessors, seed):
    chosen = seed
    for v, parents in enumerate(predecessors):
        if parents and chosen & parents == parents:
            chosen |= 1 << v
    return chosen


def cover_parents(predecessors):
    """Compute the transitive reduction of this topologically ordered DAG."""
    ancestors = []
    covers = []
    for parents in predecessors:
        indirect = 0
        for u, earlier in enumerate(ancestors):
            if parents & (1 << u):
                indirect |= earlier
        ancestors.append(parents | indirect)
        covers.append(parents & ~indirect)
    return covers


def quota_test(predecessors, center, type_a):
    """Prepare a predicate for exact quotas with the center of type A."""
    n = len(predecessors)
    all_items = (1 << n) - 1
    assert type_a & (1 << center)
    type_b = all_items ^ type_a
    count_a, count_b = type_a.bit_count(), type_b.bit_count()
    incoming = predecessors[center]
    need_b = (closure(predecessors, type_a) & type_b).bit_count()
    need_a = (closure(predecessors, type_b) & type_a).bit_count()
    exception_min_b = count_b + 1
    if incoming and not incoming & type_b:
        for v in range(n):
            bit = 1 << v
            if not type_a & bit:
                continue
            forced = closure(predecessors, type_a ^ bit)
            if not forced & bit:
                exception_min_b = min(exception_min_b, (forced & type_b).bit_count())

    def feasible(a, b):
        if not (0 <= a <= count_a and 0 <= b <= count_b):
            return False
        if a == count_a:
            return b >= need_b
        if b == count_b:
            return a >= need_a
        if not incoming or incoming & type_b or count_a - a >= 2:
            return True
        return b >= exception_min_b

    return feasible


def independent_set_masks(n, edges):
    edge_masks = [(1 << u) | (1 << v) for u, v in edges]
    for chosen in range(1 << n):
        if all(chosen & edge != edge for edge in edge_masks):
            yield chosen


def independent_set_instance(n, edges):
    m = len(edges)
    modulus = m + 1
    shortcuts = [(v, j) for j, edge in enumerate(edges) for v in edge]
    predecessors = star_instance(n, m, shortcuts)
    weights = [modulus] * n + [(n + 1) * modulus] + [1] * m
    return predecessors, weights


def all_subset_weights(weights):
    result = [0]
    for weight in weights:
        result += [w + weight for w in result]
    return result


def verify_reduction(max_vertices=5):
    graphs = targets = 0
    for n in range(1, max_vertices + 1):
        possible_edges = list(combinations(range(n), 2))
        for graph_mask in range(1 << len(possible_edges)):
            edges = [e for j, e in enumerate(possible_edges) if graph_mask & (1 << j)]
            pred, weights = independent_set_instance(n, edges)
            assert cover_parents(pred) == star_instance(n, len(edges), [])
            totals = all_subset_weights(weights)
            histogram = Counter(totals[mask] for mask in weakly_closed_sets(pred))
            independent = Counter(s.bit_count() for s in independent_set_masks(n, edges))
            for k in range(n + 1):
                capacity = (n + 1 + k) * (len(edges) + 1)
                assert histogram[capacity] == independent[k], (n, edges, k)
                targets += 1
            graphs += 1
    return graphs, targets


def verify_two_weights(max_order=7):
    structures = colorings = quotas = 0
    for n in range(1, max_order + 1):
        all_mask = (1 << n) - 1
        for inputs in range(n):
            outputs = n - 1 - inputs
            possible = [(i, j) for i in range(inputs) for j in range(outputs)]
            for edge_mask in range(1 << len(possible)):
                shortcuts = [e for j, e in enumerate(possible) if edge_mask & (1 << j)]
                pred = star_instance(inputs, outputs, shortcuts)
                oracle = list(weakly_closed_sets(pred))
                structures += 1
                for type_a in range(1 << n):
                    if not type_a & (1 << inputs):
                        continue
                    type_b = all_mask ^ type_a
                    actual = {((s & type_a).bit_count(), (s & type_b).bit_count()) for s in oracle}
                    feasible = quota_test(pred, inputs, type_a)
                    for a in range(type_a.bit_count() + 1):
                        for b in range(type_b.bit_count() + 1):
                            assert feasible(a, b) == ((a, b) in actual), (pred, type_a, a, b)
                            quotas += 1
                    colorings += 1
    return structures, colorings, quotas


def worked_examples():
    for name, edges in [
        ("four-vertex path", [(0, 1), (1, 2), (2, 3)]),
        ("three-leaf star", [(0, 1), (0, 2), (0, 3)]),
    ]:
        pred, weights = independent_set_instance(4, edges)
        all_weights = all_subset_weights(weights)
        under_capacity = [all_weights[s] for s in weakly_closed_sets(pred) if all_weights[s] <= 32]
        print(name, "optimum", max(under_capacity), "exact fills", under_capacity.count(32))


if __name__ == "__main__":
    print("input graphs, exact-fill targets:", verify_reduction(), flush=True)
    print("stars with shortcuts, weight-type assignments, quota pairs:", verify_two_weights(), flush=True)
    worked_examples()
