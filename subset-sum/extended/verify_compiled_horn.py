"""Check the budget DP over decomposable circuits against the original Horn rules.

The small reference compiler below splits independent components and branches
on the first remaining variable. The polynomial-size compiler used in the
theorem is Capelli's construction. This test checks the budget computation,
including support smoothing, on concrete circuits with verified semantics.
"""
from functools import lru_cache
from fractions import Fraction
from itertools import permutations
from random import Random


def rule_scopes(pred):
    return {frozenset(incoming) | {v} for v, incoming in enumerate(pred) if incoming}


def beta_order(scopes, n):
    remaining = set(range(n))
    edges = set(scopes)
    order = []
    while remaining:
        for v in sorted(remaining):
            incident = sorted((e for e in edges if v in e), key=len)
            if all(a <= b for a, b in zip(incident, incident[1:])):
                break
        else:
            return None
        edges = {e - {v} for e in edges}
        remaining.remove(v)
        order.append(v)
    return order


def valid_elimination(scopes, order):
    edges = set(scopes)
    for v in order:
        incident = [e for e in edges if v in e]
        if any(not (a <= b or b <= a) for a in incident for b in incident):
            return False
        edges = {e - {v} for e in edges}
    return True


def canonical(clauses):
    return tuple(sorted({tuple(sorted(c)) for c in clauses}))


@lru_cache(maxsize=None)
def small_compiler(clauses):
    if not clauses:
        return ("true",)
    if () in clauses:
        return ("false",)
    component = set(clauses[:1])
    variables = {abs(x) for x in clauses[0]}
    while True:
        shared = {c for c in clauses if any(abs(x) in variables for x in c)}
        if shared == component:
            break
        component = shared
        variables = {abs(x) for c in component for x in c}
    if len(component) < len(clauses):
        return ("and", small_compiler(canonical(component)),
                small_compiler(canonical(set(clauses)-component)))
    v = min(variables)
    def condition(literal):
        return small_compiler(canonical(
            tuple(x for x in c if x != -literal) for c in clauses if literal not in c))
    return ("or", ("and", ("lit", v), condition(v)),
            ("and", ("lit", -v), condition(-v)))


@lru_cache(maxsize=None)
def support(gate):
    if gate[0] == "lit":
        return frozenset({abs(gate[1])-1})
    if len(gate) == 1:
        return frozenset()
    a, b = (support(g) for g in gate[1:])
    if gate[0] == "and":
        assert not a & b
    return a | b


def compiled_pack(root, pred, costs, profits, cap, eps):
    n = len(pred)
    eligible = set()
    for v in range(n):
        closure = {v}
        while True:
            enlarged = closure | {i for i, tail in enumerate(pred) if tail and tail <= closure}
            if enlarged == closure:
                break
            closure = enlarged
        if sum(costs[i] for i in closure) <= cap:
            eligible.add(v)
    P = max((profits[i] for i in eligible), default=0)
    if not P:
        return 0
    units = profits if eps is None else [
        p*n*eps.denominator//(eps.numerator*P) if i in eligible else 0
        for i, p in enumerate(profits)]

    def merge(left, right):
        result = {}
        for a, (ca, ma) in left.items():
            for b, (cb, mb) in right.items():
                candidate = (ca+cb, ma | mb)
                if ca+cb <= cap and (a+b not in result or candidate < result[a+b]):
                    result[a+b] = candidate
        return result

    def smooth(table, missing):
        for v in sorted(missing & eligible):
            options = {0: (0, 0)}
            if units[v] > 0:
                options[units[v]] = (costs[v], 1 << v)
            table = merge(table, options)
        return table

    @lru_cache(maxsize=None)
    def evaluate(g):
        kind = g[0]
        if kind == "false":
            return {}
        if kind == "true" or (kind == "lit" and g[1] < 0):
            return {0: (0, 0)}
        if kind == "lit":
            v = g[1]-1
            return {units[v]: (costs[v], 1 << v)} if v in eligible else {}
        l, r = g[1:]
        if kind == "and":
            return merge(evaluate(l), evaluate(r))
        result = {}
        for child in (l, r):
            for h, value in smooth(evaluate(child), support(g)-support(child)).items():
                if h not in result or value < result[h]:
                    result[h] = value
        return result

    table = smooth(evaluate(root), set(range(n))-support(root))
    return table[max(table)][1]


def check():
    rng = Random(121027)
    graphs = []
    for n in range(1, 4):
        arcs = [(u,v) for u in range(n) for v in range(n) if u != v]
        for mask in range(1 << len(arcs)):
            graph = [set() for _ in range(n)]
            for j, (u,v) in enumerate(arcs):
                if mask & (1 << j):
                    graph[v].add(u)
            graphs.append(graph)
    for _ in range(300):
        n = rng.randint(4, 7)
        graphs.append([{u for u in range(n) if u != v and rng.random() < 0.32}
                       for v in range(n)])
    beta_count = cycles = checks = scaled_inexact = 0
    for pred in graphs:
        n = len(pred)
        scopes = rule_scopes(pred)
        order = beta_order(scopes, n)
        if n <= 5:
            found = any(valid_elimination(scopes, p) for p in permutations(range(n)))
            assert (order is not None) == found
        if order is not None:
            beta_count += 1
            assert valid_elimination(scopes, order)
            peeled = set()
            while True:
                expanded = peeled | {v for v, tail in enumerate(pred) if tail <= peeled}
                if expanded == peeled:
                    break
                peeled = expanded
            cycles += len(peeled) < n
        clauses = canonical([tuple([-1-u for u in tail] + [v+1])
                             for v, tail in enumerate(pred) if tail])
        root = small_compiler(clauses)
        feasible = []
        for s in range(1 << n):
            selected = {i for i in range(n) if s & (1<<i)}
            if all(not tail or not tail <= selected or v in selected for v, tail in enumerate(pred)):
                feasible.append(s)
        costs = [rng.randint(1, 20) for _ in pred]
        profits = [rng.choice([0,1,2,25,100]) for _ in pred]
        def total(s, values):
            return sum(x for i,x in enumerate(values) if s & (1<<i))
        for cap in (max(1, sum(costs)//4), max(1, sum(costs)//2), sum(costs)):
            opt = max(total(s, profits) for s in feasible if total(s, costs) <= cap)
            for eps in (None, Fraction(1, 3)):
                out = compiled_pack(root, pred, costs, profits, cap, eps)
                assert out in feasible and total(out, costs) <= cap
                assert total(out, profits) >= (1-(eps or 0))*opt
                scaled_inexact += bool(eps and total(out, profits) < opt)
                checks += 1
    print("directed graphs / beta-acyclic scopes / cyclic digraphs among them:",
          len(graphs), beta_count, cycles)
    print("circuit packings against enumeration / strictly inexact scaled returns:",
          checks, scaled_inexact)


if __name__ == "__main__":
    check()
