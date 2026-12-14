"""The shortcut-graph tree-decomposition algorithm. Only Python 3.10+ is needed."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import ceil
from random import Random

from verify_extension import all_shapes, closed_masks, compact, off_list, subtotal_table


def elimination_bags(n_inputs, shortcuts):
    """Build a valid decomposition with a min-degree heuristic.

    The width of this particular decomposition bounds this implementation.
    Optimal-width recognition is not needed for these independent checks.
    """
    n = n_inputs + len(shortcuts)
    neighbours = {v: set() for v in range(n)}
    real_edges = []
    for j, sources in enumerate(shortcuts, n_inputs):
        for i in range(n_inputs):
            if sources & (1 << i):
                neighbours[i].add(j)
                neighbours[j].add(i)
                real_edges.append((i, j))
    order, bags = [], {}
    while neighbours:
        v = min(neighbours, key=lambda u: (len(neighbours[u]), u))
        later = neighbours.pop(v)
        order.append(v)
        bags[v] = tuple(sorted({v} | later))
        for u in later:
            neighbours[u].discard(v)
            neighbours[u].update(later - {u})
    rank = {v: j for j, v in enumerate(order)}
    children = defaultdict(list)
    for v in order:
        separator = set(bags[v]) - {v}
        parent = min(separator, key=rank.get) if separator else None
        children[parent].append(v)
    introduced_edges = defaultdict(list)
    for i, j in real_edges:
        introduced_edges[min((i, j), key=rank.get)].append((i, j))
    return order, bags, children, introduced_edges, len(real_edges)


def decomp_opt(inputs, center, outputs, shortcuts, capacity, epsilon=None):
    weights = tuple(inputs) + tuple(outputs)
    r = len(inputs)
    order, bags, children, introduced, edge_count = elimination_bags(r, shortcuts)
    width = max((len(b) - 1 for b in bags.values()), default=0)
    den = None if epsilon is None else ceil(2 * (10 * (len(weights) + 1) + 2 * edge_count + 5) / epsilon)
    off = off_list(inputs, outputs, capacity, den)
    budget = capacity - center
    if budget < 0:
        return max(off), width

    def clean(table):
        return {key: kept for key, values in table.items()
                if (kept := compact(values, budget, den))}

    separators, results = {}, {}
    for owner in [*order, None]:
        bag = bags[owner] if owner is not None else ()
        place = {v: j for j, v in enumerate(bag)}
        # Labels are 1 for selected, 0 for omitted, 2 for witnessed omission.
        current = {assignment: [0] for assignment in product((0, 1), repeat=len(bag))}
        for child in children[owner]:
            overlap = [place[v] for v in separators[child]]
            joined = defaultdict(set)
            for a, av in current.items():
                for b, bv in results[child].items():
                    if any((a[j] == 1) != (v == 1) for j, v in zip(overlap, b)):
                        continue
                    code = list(a)
                    for j, v in zip(overlap, b):
                        if v == 2:
                            code[j] = 2
                    chosen = joined[tuple(code)]
                    chosen.update(x+y for x in av for y in bv if x+y <= budget)
            current = clean(joined)
        if owner is None:
            on = current.get((), [])
            return max([*off, *(center + s for s in on)]), width
        seen = defaultdict(set)
        for a, av in current.items():
            code = list(a)
            for i, y in introduced[owner]:
                u, v = place[i], place[y]
                if code[u] == 0 and code[v] != 1:
                    code[v] = 2
            j = place[owner]
            if owner >= r and code[j] == 0:
                continue
            weight = weights[owner] if code[j] == 1 else 0
            del code[j]
            seen[tuple(code)].update(s + weight for s in av if s + weight <= budget)
        separators[owner] = tuple(v for v in bag if v != owner)
        results[owner] = clean(seen)
    raise AssertionError("empty decomposition root was not reached")


def check():
    rng = Random(113986)
    structures = forests = above_one = 0
    for n in range(1, 8):
        for r, shortcuts in all_shapes(n):
            weights = [rng.randint(1, 30) for _ in range(n)]
            cap = rng.randint(max(weights), sum(weights))
            sums = subtotal_table(weights)
            actual = {sums[mask] for mask in closed_masks(r, shortcuts) if sums[mask] <= cap}
            optimum = max(actual)
            args = weights[:r], weights[r], weights[r+1:], shortcuts, cap
            exact, width = decomp_opt(*args)
            approximate, _ = decomp_opt(*args, epsilon=Fraction(1, 4))
            assert exact == optimum and approximate in actual and 4 * approximate >= 3 * optimum
            structures += 1
            forests += width <= 1
            above_one += width > 1
    print("Shortcut graph decomposition: structures / width at most one / width above one:",
          structures, forests, above_one)


if __name__ == "__main__":
    check()
