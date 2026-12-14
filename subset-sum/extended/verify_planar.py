"""Verify one-sided BFS shifting for star-reduction SSGW. Python 3.10+.

Inputs and outputs are the two sides of the shortcut graph. Each output is given
as a bitmask of its extra input neighbours. Center arcs are always present.
The residual DP uses a valid minimum-degree elimination decomposition. The
proved runtime uses a bounded-width decomposition, which this heuristic need
not return on arbitrary inputs. All test graph families are planar by construction.
"""

from bisect import bisect_right
from collections import defaultdict, deque
from fractions import Fraction
from itertools import product
from math import ceil
from random import Random


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def weight_table(weights):
    sums = [0]
    for w in weights:
        sums += [s + w for s in sums]
    return sums


def direct_feasible(inputs, center, outputs, extra):
    """Oracle: enumerate whole subsets and check every direct predecessor."""
    n = len(inputs)
    weights = [*inputs, center, *outputs]
    sums = weight_table(weights)
    parents = [0] * n + [(1 << n) - 1] + [p | (1 << n) for p in extra]
    on, off = [], set()
    for mask, value in enumerate(sums):
        if any(p and mask & p == p and not (mask & (1 << v))
               for v, p in enumerate(parents)):
            continue
        if mask & (1 << n):
            on.append((mask & ((1 << n) - 1), value))
        else:
            off.add(value)
    return on, off


def off_spectrum(inputs, outputs):
    """All center-off sums (if inputs exist, at least one must be omitted)."""
    full = 0
    possible = {0} if not inputs else set()
    for w in inputs:
        possible |= {s+w for s in possible} | {full}
        full += w
    for w in outputs:
        possible |= {s+w for s in possible}
    return possible


def input_layers(n, extra):
    neighbours = [set() for _ in range(n + len(extra))]
    for y, p in enumerate(extra, n):
        for i in bits(p):
            neighbours[y].add(i)
            neighbours[i].add(y)
    depths = [-1] * len(neighbours)
    for start in range(n):
        if depths[start] >= 0:
            continue
        queue = deque([start])
        depths[start] = 0
        while queue:
            v = queue.popleft()
            for u in neighbours[v]:
                if depths[u] < 0:
                    depths[u] = depths[v] + 1
                    queue.append(u)
    assert all(d >= 0 and d % 2 == 0 for d in depths[:n])
    return [d // 2 for d in depths[:n]]


def reduction_bags(r, extra, frozen, prewitness=True):
    """Return the bag forest, assigning each retained shortcut to one bag."""
    ys = range(r, r + len(extra))
    free = {y for y, p in zip(ys, extra) if prewitness and p & frozen}
    graph = {v: set() for v in range(r + len(extra)) if v >= r or not frozen & (1 << v)}
    edges = []
    for y, parents in zip(ys, extra):
        if y not in free:
            for i in bits(parents & ~frozen):
                graph[i].add(y)
                graph[y].add(i)
                edges.append((i, y))
    order, bags = [], {}
    while graph:
        v = min(graph, key=lambda u: (len(graph[u]), u))
        later = graph.pop(v)
        order.append(v)
        bags[v] = tuple(sorted({v} | later))
        for u in later:
            graph[u].discard(v)
            graph[u].update(later - {u})
    rank = {v: j for j, v in enumerate(order)}
    children = defaultdict(list)
    for v in order:
        separator = set(bags[v]) - {v}
        parent = min(separator, key=rank.get) if separator else None
        children[parent].append(v)
    owned = defaultdict(list)
    for i, y in edges:
        owned[min((i, y), key=rank.get)].append((i, y))
    return free, order, bags, children, owned


def trim(values, den):
    if den is None:
        return values
    kept = []
    for x in sorted(values):
        if not kept or x * den > kept[-1] * (den+1):
            kept.append(x)
    return kept


def residual_spectrum(inputs, center, outputs, extra, frozen, delta=None, prewitness=True):
    """Full or trimmed attainable totals conditioned on choosing the center."""
    r = len(inputs)
    weights = [*inputs, *outputs]
    free, order, bags, children, owned = reduction_bags(r, extra, frozen, prewitness)
    den = None if delta is None else ceil(2*(4*len(weights)+5)/delta)
    separators, results = {}, {}
    for v in [*order, None]:
        bag = bags.get(v, ())
        states = {(sum(1 << x for x, b in zip(bag, a) if b), 0): {0}
                  for a in product((0, 1), repeat=len(bag))}
        for child in children[v]:
            compat = defaultdict(list)
            for (chosen, witnessed), totals in results[child].items():
                compat[chosen].append((witnessed, totals))
            joined = defaultdict(set)
            for (chosen, witnessed), totals in states.items():
                for other, vals in compat[chosen & separators[child]]:
                    joined[chosen, witnessed | other].update(a+b for a in totals for b in vals)
            states = {key: trim(vals, den) for key, vals in joined.items()}
        if v is None:
            return {center + value for value in states.get((0, 0), ())}
        merged = defaultdict(set)
        for (chosen, witnessed), vals in states.items():
            for i, y in owned[v]:
                if not (chosen & ((1 << i) | (1 << y))):
                    witnessed |= 1 << y
            if v >= r and not ((chosen | witnessed) & (1 << v)) and v not in free:
                continue
            w = weights[v] if chosen & (1 << v) else 0
            key = (chosen & ~(1 << v), witnessed & ~(1 << v))
            merged[key].update(x + w for x in vals)
        separators[v] = sum(1 << u for u in bag if u != v)
        results[v] = {key: trim(vals, den) for key, vals in merged.items()}
    raise AssertionError("Missing root")


def best_at(values, capacity):
    j = bisect_right(values, capacity)
    return values[j-1] if j else 0


def check_shifts(inputs, center, outputs, extra, q, all_on, off, oracle=None, rounding=False):
    layer = input_layers(len(inputs), extra)
    exact = set(off)
    approx = set(off)
    variable_sums = sorted(set(all_on) | off)
    for residue in range(q):
        frozen = sum(1 << i for i, d in enumerate(layer) if d % q == residue)
        attainable = residual_spectrum(inputs, center, outputs, extra, frozen)
        assert attainable <= all_on
        if oracle is not None:
            expected = {value for mask, value in oracle if not mask & frozen}
            assert attainable == expected
        exact |= attainable
        if rounding:
            clipped = residual_spectrum(inputs, center, outputs, extra, frozen, Fraction(1, 6))
            assert clipped <= attainable
            approx |= clipped
    retained, trimmed = sorted(exact), sorted(approx)
    strict = 0
    for cap in range(max([center, *inputs, *outputs]), sum(inputs)+sum(outputs)+center+1):
        opt = best_at(variable_sums, cap)
        result = best_at(retained, cap)
        assert result <= opt and q * result >= (q-1) * opt
        strict += result < opt
        if rounding:
            rounded = best_at(trimmed, cap)
            assert 6 * q * rounded >= 5 * (q-1) * opt and rounded <= opt
    return sum(inputs)+sum(outputs)+center-max([center, *inputs, *outputs])+1, strict


def check_tiny():
    count = frozen_count = caps = strict = 0
    for n in range(7):
        for r in range(n+1):
            for extra in product(range(1 << r), repeat=n-r):
                # All split-order graphs here are planar except K3,3.
                if r == n-r == 3 and extra == (7, 7, 7):
                    continue
                inputs = [1+(i*3+1) % 7 for i in range(r)]
                outputs = [1+(j*2+3) % 6 for j in range(n-r)]
                center = 2+(r+sum(extra)) % 9
                direct, off = direct_feasible(inputs, center, outputs, extra)
                assert off == off_spectrum(inputs, outputs)
                on = {value for _, value in direct}
                for q in (2, 3, 4):
                    budgets, suboptimal = check_shifts(inputs, center, outputs, extra, q, on, off, direct)
                    frozen_count += q
                    caps += budgets
                    strict += suboptimal
                count += 1
    print("Tiny planar shapes / certified frozen spectra / budget and q tests / strict losses:",
          count, frozen_count, caps, strict)


def grid(rows, cols):
    cells = list(product(range(rows), range(cols)))
    black = {cell: i for i, cell in enumerate((u for u in cells if sum(u)%2 == 0))}
    extra = []
    for i,j in cells:
        if (i+j)%2:
            extra.append(sum(1 << black[v] for v in [(i+1,j),(i-1,j),(i,j+1),(i,j-1)] if v in black))
    return len(black), extra


def subdivided_wheel(rim, transpose=False):
    pairs = [(0,i+1) for i in range(rim)] + [(i+1,(i+1)%rim+1) for i in range(rim)]
    if transpose:
        return len(pairs), [sum(1 << e for e,pair in enumerate(pairs) if v in pair)
                            for v in range(rim+1)]
    return rim+1, [(1 << a)|(1 << b) for a,b in pairs]


def large_reference(inputs, center, outputs, extra):
    """Separate oracle: enumerate input assignments, complete free outputs by subset sum."""
    source_totals = weight_table(inputs)
    all_sums = 0
    for chosen, wt in enumerate(source_totals):
        forced = center + wt
        free = 1
        for v,p in zip(outputs, extra):
            if p & chosen == p:
                forced += v
            else:
                free |= free << v
        all_sums |= free << forced
    return set(bits(all_sums))


def check_families():
    families = [grid(3, 7), grid(4, 5), grid(5, 5), (2, [3]*14),
                (14, [(1 << 14)-1]*2), subdivided_wheel(8), subdivided_wheel(6, True)]
    seed = Random(261126)
    count = checks = caps = strict = 0
    for r, extra in families:
        for trial in range(2):
            inputs = [seed.randint(1, 38) for _ in range(r)]
            outputs = [seed.randint(1, 38) for _ in extra]
            center = seed.randint(1, 38) if trial == 0 else sum(inputs)+sum(outputs)+1
            on = large_reference(inputs, center, outputs, extra)
            off = off_spectrum(inputs, outputs)
            assert residual_spectrum(inputs, center, outputs, extra, 0) == on
            for q in (2, 3, 4):
                budgets, suboptimal = check_shifts(inputs, center, outputs, extra, q, on, off, rounding=True)
                caps += budgets
                strict += suboptimal
                checks += q
            count += 1
    print("Explicit planar families / assignments / rounded residual spectra /",
          "budget and q tests / strict exact-shift losses:", len(families), count, checks, caps, strict)


def check_counterexample():
    # i -> z -> y together with i -> y. Freezing i off witnesses omission of y.
    args = [2], 4, [3], [1], 1
    assert residual_spectrum(*args) == {4, 7}
    assert residual_spectrum(*args, prewitness=False) == {7}
    print("Frozen-input witness example, C=5: correct optimum 4, naive optimum 3.")


def check_substantive_trimming():
    """Near-equal large weights make inexact list trimming observable."""
    r, extra = grid(4, 4)
    rng = Random(202702)
    inputs = [2000+rng.randrange(16) for _ in range(r)]
    outputs = [2000+rng.randrange(16) for _ in extra]
    center = 2900
    layers = input_layers(r, extra)
    lost = lesser = tested = 0
    for j in range(3):
        frozen = sum(1 << i for i, d in enumerate(layers) if d%3 == j)
        exact = sorted(residual_spectrum(inputs, center, outputs, extra, frozen))
        rounded = sorted(residual_spectrum(inputs, center, outputs, extra, frozen, Fraction(1, 6)))
        assert set(rounded) <= set(exact)
        lost += len(exact) - len(rounded)
        for cap in range(center, max(exact)+1):
            best = best_at(exact, cap)
            estimate = best_at(rounded, cap)
            assert 6*estimate >= 5*best
            lesser += estimate < best
            tested += 1
    assert lost > 0 and lesser > 0
    print("Actual trimming on 4x4 grid: reachable totals discarded across shifts /",
          "strict losses / checked budgets:", lost, lesser, tested)


if __name__ == "__main__":
    check_counterexample()
    check_tiny()
    check_families()
    check_substantive_trimming()
