"""Internal vertices, two-weight bipartite hardness, and capacity witnesses.

Python 3.10 or later, standard library only. Each entry in parents represents
the direct in-neighbours of one vertex, as a bit mask. Positive integer weights.
"""

from collections import Counter
from itertools import combinations
from math import gcd
from random import Random


def small_subsets(vertices, limit):
    for size in range(min(limit, len(vertices)) + 1):
        for chosen in combinations(vertices, size):
            yield sum(1 << i for i in chosen)


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def ordinary_sums(vertices, weights):
    reachable = 1
    for i in vertices:
        reachable |= reachable << weights[i]
    return reachable


def covered_source_sums(sources, weights, requirements):
    """Bits encode total selected source weight, masks encode witnessed omissions."""
    target = (1 << len(requirements)) - 1
    reachable = {0: 1}
    for i in sources:
        hits = sum(1 << j for j, mask in enumerate(requirements) if mask & (1 << i))
        update = {}
        for covered, sums in reachable.items():
            update[covered] = update.get(covered, 0) | (sums << weights[i])
            new = covered | hits
            update[new] = update.get(new, 0) | sums
        reachable = update
    return reachable.get(target, 0)


def core_spectrum(parents, weights):
    """Yield (internal weight, leaf unit, bitset of normalized leaf totals).

    Each internal assignment is independent, even in the presence of cycles.
    In particular a huge internal weight will never dimension the DP table.
    """
    n = len(weights)
    if len(parents) != n or any(w <= 0 for w in weights):
        raise ValueError("need matching order and positive weights")
    outgoing = 0
    for p in parents:
        outgoing |= p
    src = [i for i, p in enumerate(parents) if not p]
    inner = [i for i, p in enumerate(parents) if p and outgoing & (1 << i)]
    sink = [i for i, p in enumerate(parents) if p and not outgoing & (1 << i)]
    inner_mask = sum(1 << i for i in inner)
    leaf = src + sink
    unit = gcd(*(weights[i] for i in leaf)) or 1
    normalized = {i: weights[i] // unit for i in leaf}
    small = max(normalized.values(), default=1) - 1
    sink_total = sum(normalized[i] for i in sink)
    for q in small_subsets(inner, len(inner)):
        absent_inner = inner_mask ^ q
        demanding_inner = [i for i in indices(absent_inner) if not parents[i] & absent_inner]
        relevant_sinks = [i for i in sink if not parents[i] & absent_inner]
        reachable = 0
        # Sparse selected sources; remaining eligible sinks are independent.
        for x in small_subsets(src, small):
            selected = x | q
            if any(parents[i] & selected == parents[i] for i in demanding_inner):
                continue
            forced = {i for i in relevant_sinks if parents[i] & selected == parents[i]}
            base = sum(normalized[i] for i in indices(x)) + sum(normalized[i] for i in forced)
            reachable |= ordinary_sums((i for i in sink if i not in forced), normalized) << base
        # Sparse omitted sinks; each unsatisfied condition needs an omitted source.
        for y in small_subsets(sink, small):
            demanding = demanding_inner + [i for i in relevant_sinks if y & (1 << i)]
            required = [parents[i] & ~inner_mask for i in demanding]
            if 0 in required:
                continue
            sink_weight = sink_total - sum(normalized[i] for i in indices(y))
            reachable |= covered_source_sums(src, normalized, required) << sink_weight
        if reachable:
            yield sum(weights[i] for i in indices(q)), unit, reachable


def direct_feasible(parents, mask):
    return all(not p or p & mask != p or mask & (1 << v) for v, p in enumerate(parents))


def trie_preprocess(parents):
    n = len(parents)
    # State zero is an absorbing dead end and state one is the root.
    transitions, heads = [[0] * n, [0] * n], [[], []]
    for v, mask in enumerate(parents):
        if not mask:
            continue
        state = 1
        for u in indices(mask):
            if not transitions[state][u]:
                transitions[state][u] = len(transitions)
                transitions.append([0] * n)
                heads.append([])
            state = transitions[state][u]
        heads[state].append(v)
    return transitions, heads


def trie_witness(table, chosen):
    """Deterministic verification after guessing a short sorted tuple."""
    transitions, heads = table
    for length in range(1, len(chosen) + 1):
        for subset in combinations(chosen, length):
            state = 1
            for v in subset:
                state = transitions[state][v]
            if len(heads[state]) > len(chosen) or any(v not in chosen for v in heads[state]):
                return False
    return True


def bounded_coin_tail(counts, target):
    """Bounded subset sum in a number of small-integer RAM steps depending on W.

    counts[a-1] copies of normalized weight a. The // by a small integer
    below can be a lookup of a quotient after parameterized preprocessing.
    """
    w = len(counts)
    if target < 0:
        return False
    prefix = []
    used = 0
    for a, count in enumerate(counts, 1):
        take = min(count, (target - used) // a)
        used += a * take
        prefix.append(take)
    slack = target - used
    if not slack:
        return True
    if slack >= w or all(x == y for x, y in zip(prefix, counts)):
        return False
    cap = w * w
    limit = (1 << (cap + 1)) - 1
    left = right = 1
    for a, (p, c) in enumerate(zip(prefix, counts), 1):
        for _ in range(min(p, cap // a)):
            left = (left | (left << a)) & limit
        for _ in range(min(c - p, cap // a)):
            right = (right | (right << a)) & limit
    return bool((left << slack) & right)


def check_tail_subset_sum():
    from itertools import product

    tests = 0
    for w in range(1, 6):
        for counts in product(range(4), repeat=w):
            truth = 1
            for a, c in enumerate(counts, 1):
                for _ in range(c):
                    truth |= truth << a
            for target in range(truth.bit_length() + 2):
                assert bounded_coin_tail(counts, target) == bool(truth & (1 << target))
                tests += 1
    rng = Random(20270221)
    for _ in range(120):
        counts = [rng.randrange(75) for _ in range(rng.randint(1, 10))]
        truth = 1
        for a, c in enumerate(counts, 1):
            for _ in range(c):
                truth |= truth << a
        for _ in range(10):
            target = rng.randrange(truth.bit_length() + 2)
            assert bounded_coin_tail(counts, target) == bool(truth & (1 << target))
            tests += 1
    print("Bounded subset-sum tail routine / direct comparison targets:", tests)


def has_cycle(parents):
    removed = 0
    while True:
        nxt = removed
        for i, mask in enumerate(parents):
            if not mask & ~removed:
                nxt |= 1 << i
        if nxt == removed:
            return nxt != (1 << len(parents)) - 1
        removed = nxt


def check_numeric(parents, weights, feasible):
    totals = [0]
    for w in weights:
        totals += [s + w for s in totals]
    expected = {totals[s] for s in feasible}
    derived = {base + g * k for base, g, bits in core_spectrum(parents, weights)
               for k in indices(bits)}
    assert derived == expected, (parents, weights, expected ^ derived)


def check_small_digraphs():
    graphs = cyclic = assignments = witnesses = 0
    for n in range(1, 5):
        arcs = [(u,v) for u in range(n) for v in range(n) if u != v]
        for edges in range(1 << len(arcs)):
            parents = [0] * n
            for j in indices(edges):
                u, v = arcs[j]
                parents[v] |= 1 << u
            graphs += 1
            cyclic += has_cycle(parents)
            table = trie_preprocess(parents)
            feasible = []
            for mask in range(1 << n):
                truth = direct_feasible(parents, mask)
                assert trie_witness(table, tuple(indices(mask))) == truth
                witnesses += 1
                if truth:
                    feasible.append(mask)
            out = 0
            for m in parents:
                out |= m
            for weights in [[1]*n, [1+i%3 for i in range(n)],
                            [10**45+i if p and out & (1<<i) else 2+2*(i % 2)
                             for i,p in enumerate(parents)]]:
                check_numeric(parents, weights, feasible)
                assignments += 1
    print("All loopless digraphs, orders 1..4 / cyclic graphs / weight assignments / trie subset tests:",
          graphs, cyclic, assignments, witnesses)


def check_structured():
    rng = Random(920261126)
    cases = cyclic = 0
    for r, h, m in [(6, 0, 5), (4, 2, 5), (3, 4, 3), (1, 0, 9), (0, 3, 1)]:
        for _ in range(40):
            parents = [0]*(r+h+m)
            for v in range(r,len(parents)):
                for u in range(r+h):
                    if u != v and rng.randrange(3) == 0:
                        parents[v] |= 1 << u
            weights = [rng.choice([1,2]) for _ in parents]
            for i in range(r,r+h):
                if parents[i] and any(p & (1 << i) for p in parents):
                    weights[i] += 10**30
            possible = [x for x in range(1 << len(parents)) if direct_feasible(parents,x)]
            check_numeric(parents,weights,possible)
            cases += 1
            cyclic += has_cycle(parents)
    print("Seeded larger spectra / cyclic among them:", cases, cyclic)


def check_bipartite_hardness():
    graphs = targets = 0
    for n in range(1, 6):
        possible_edges = [(1 << a) | (1 << b) for a,b in combinations(range(n),2)]
        for graph in range(1 << len(possible_edges)):
            edges = [possible_edges[i] for i in indices(graph)]
            parents = [0]*n + edges
            multiplicity = Counter()
            for s in range(1 << len(parents)):
                if direct_feasible(parents,s):
                    multiplicity[(s & ((1<<n)-1)).bit_count(), (s >> n).bit_count()] += 1
            independent = Counter(s.bit_count() for s in range(1 << n)
                                  if all(s & e != e for e in edges))
            for k in range(2,n+1):
                b = k + 1
                got = sum(count for (i,o),count in multiplicity.items()
                          if i*b + o*(b+1) == k*b)
                assert got == independent[k]
                targets += 1
            graphs += 1
    print("Bipartite two-consecutive-weight reduction, graphs / exact count targets:", graphs, targets)


if __name__ == "__main__":
    check_small_digraphs()
    check_structured()
    check_bipartite_hardness()
    check_tail_subset_sum()
