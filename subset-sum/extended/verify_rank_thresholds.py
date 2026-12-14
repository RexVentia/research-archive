"""Deterministic rank-sensitive algorithms for subset sum with weak digraph constraints.

Use Python 3.10 or newer. Vertices are ordered as inputs, the center, then outputs.
Each shortcut mask is a set of input vertices. All returned integers are actual
selection masks. Scores are integral, with exact arithmetic for thresholds.
"""

from collections import deque
from fractions import Fraction
from itertools import combinations, product
from random import Random


def bits(mask):
    while mask:
        first = mask & -mask
        yield first.bit_length() - 1
        mask ^= first


def powers_with_bound(items, bound):
    for k in range(min(len(items), bound) + 1):
        for group in combinations(items, k):
            yield sum(1 << v for v in group)


def score(mask, weights):
    return sum(weights[v] for v in bits(mask))


def fill(selected, choices, weights, capacity):
    value = score(selected, weights)
    for v in bits(choices):
        if value + weights[v] <= capacity:
            selected |= 1 << v
            value += weights[v]
    return selected


def few_edge_cover(edges, weights):
    """Minimum-weight transversal of a family with at most two different edges."""
    if not edges:
        return 0
    a = edges[0]
    cheapest = lambda mask: min(bits(mask), key=lambda v: (weights[v], v))
    if len(edges) == 1:
        return 1 << cheapest(a)
    b = edges[1]
    result = (1 << cheapest(a)) | (1 << cheapest(b))
    if a & b:
        shared = 1 << cheapest(a & b)
        if score(shared, weights) < score(result, weights):
            result = shared
    return result


def ranked_cover(edges, weights):
    """Primal-dual cover: tighten a dual variable, include all newly tight inputs."""
    if len(edges) <= 2:
        return few_edge_cover(edges, weights)
    slack = list(weights)
    cover = 0
    for edge in edges:
        if edge & cover:
            continue
        vertices = list(bits(edge))
        delta = min(slack[v] for v in vertices)
        for v in vertices:
            slack[v] -= delta
            if slack[v] == 0:
                cover |= 1 << v
    return cover


def bipartite_cover(edges, weights, left):
    """Exact weighted vertex cover by a cut. Singles must be present in the cover."""
    forced = 0
    for e in edges:
        if e.bit_count() == 1:
            forced |= e
    pairs = [e for e in edges if not e & forced]
    active = 0
    for e in pairs:
        if e.bit_count() != 2 or (left & e).bit_count() != 1:
            raise ValueError("provide a bipartition of the two-input conflict graph")
        active |= e
    s, t = len(weights), len(weights) + 1
    residual = [dict() for _ in range(t + 1)]

    def link(i, j, capacity):
        residual[i][j] = capacity
        residual[j][i] = 0

    infinity = 1 + score(active, weights)
    for v in bits(active):
        if (1 << v) & left:
            link(s, v, weights[v])
        else:
            link(v, t, weights[v])
    for e in pairs:
        link(next(bits(e & left)), next(bits(e & ~left)), infinity)

    while True:
        parent = {s: None}
        queue = deque([s])
        while queue and t not in parent:
            v = queue.popleft()
            for u, capacity in residual[v].items():
                if capacity and u not in parent:
                    parent[u] = v
                    queue.append(u)
        if t not in parent:
            reachable = sum(1 << v for v in parent if v < len(weights))
            return forced | (active & left & ~reachable) | (active & ~left & reachable)
        path = []
        v = t
        while v != s:
            u = parent[v]
            path.append((u, v))
            v = u
        delta = min(residual[u][v] for u, v in path)
        for u, v in path:
            residual[u][v] -= delta
            residual[v][u] += delta


def pack(inputs, center, outputs, shortcuts, capacity, rank=2, *,
         model="fitting", epsilon=None, left=None, interval_cover=None):
    """Return a feasible mask.

    fitting: each output fits. General allows overweight outputs. With exceptions
    branches on an omission witness for each overweight output. In bipartite mode
    use epsilon and the left side of the input conflict graph, in any weight model.
    Pass rank=None for the unrestricted 3/4 or 1/2 algorithm.
    """
    if rank is None and (model == "exceptions" or epsilon is not None or interval_cover is not None):
        raise ValueError("unrestricted rank supports the fitting and general models")
    if (rank is not None and rank < 2) or model not in {"fitting", "general", "exceptions"}:
        raise ValueError("rank at least two and a supported weight model are required")
    n = len(inputs)
    weights = tuple(inputs) + (center,) + tuple(outputs)
    ins = (1 << n) - 1
    all_vertices = (1 << len(weights)) - 1
    out_ids = list(range(n + 1, len(weights)))
    if len(outputs) != len(shortcuts) or any(s < 0 or s & ~ins for s in shortcuts):
        raise ValueError("invalid shortcut masks")
    if capacity <= 0 or any(w <= 0 for w in weights):
        raise ValueError("positive integer weights and capacity are required")
    if sum(weights) <= capacity:
        return all_vertices
    if epsilon is not None:
        if not (0 < epsilon < 1) or left is None:
            raise ValueError("supply a rational error and bipartition")
        theta = Fraction(epsilon)
    elif rank is None:
        theta = Fraction(1, 2) if model == "general" else Fraction(1, 4)
    elif model == "general":
        theta = Fraction(rank - 1, 2*rank - 1)
    else:
        theta = Fraction(rank - 1, 4*rank - 2)

    heavy = sum(1 << v for v,w in enumerate(weights) if v != n and theta.denominator*w > theta.numerator*capacity)
    available = sum(1 << v for v,w in enumerate(weights) if w <= capacity)
    leaves = all_vertices ^ (1 << n)
    heavy_ids = list(bits(heavy & available))
    light = leaves & ~heavy
    overweight = [(v,s) for v,s in zip(out_ids,shortcuts) if weights[v] > capacity]
    if model == "fitting" and overweight:
        raise ValueError("some output exceeds capacity")
    for v, s in zip(out_ids, shortcuts):
        if not ((1 << v) & heavy):
            continue
        if interval_cover is not None:
            rotated = ((s << 1) & ins) | (s >> (n-1) if n else 0)
            blocks = 1 if s and s == ins else (s & ~rotated).bit_count()
            if blocks > rank:
                raise ValueError("heavy output has too many cyclic intervals")
        elif rank is not None and s.bit_count() > (2 if epsilon is not None else rank):
            raise ValueError("the heavy-output rank bound is violated")

    best, best_value = 0, 0

    def record(mask):
        nonlocal best, best_value
        val = score(mask, weights)
        if val > best_value:
            best_value, best = val, mask

    def conditioned(chosen, forbidden):
        if chosen & forbidden:
            return
        inputs_on = chosen & ins
        free_inputs = light & ins & ~forbidden
        free_outputs = 0
        edges = set()
        mandatory = chosen | (1 << n)
        known_missed = ins & ~(inputs_on | free_inputs)
        for v, mask in zip(out_ids, shortcuts):
            vbit = 1 << v
            if chosen & vbit:
                continue
            if vbit & heavy:
                if mask & known_missed:
                    continue
                e = mask & free_inputs
                if not e:
                    return
                edges.add(e)
            elif mask & inputs_on == mask:
                mandatory |= vbit
            else:
                free_outputs |= vbit
        if score(mandatory, weights) > capacity:
            return
        base = fill(mandatory, free_outputs, weights, capacity)
        if free_outputs & ~base:
            record(base)
            return
        family = sorted(edges)
        if epsilon is not None:
            cover = bipartite_cover(family, weights, left)
        elif interval_cover is not None and len(family) > 2:
            cut = next(bits(forbidden))
            order = [(cut + j) % n for j in range(1, n)]
            order = [v for v in order if free_inputs & (1 << v)]
            cover = interval_cover(family, weights, order, rank)
        elif rank is None and len(family) > 2:
            cover = free_inputs
        else:
            cover = ranked_cover(family, weights)
        record(fill(base, free_inputs & ~cover, weights, capacity))

    # Omitting one input certifies the center-off case whenever the input side is nonempty.
    witnesses = [1 << v for v in range(n)] if n else [0]
    for chosen in powers_with_bound(heavy_ids, theta.denominator // theta.numerator):
        if score(chosen, weights) > capacity:
            continue
        for missed in witnesses:
            if chosen & missed:
                continue
            record(fill(chosen, light & ~missed, weights, capacity))
            if center > capacity or not n:
                continue
            if model == "exceptions" and overweight:
                witness_pools = [tuple(bits(mask)) for _,mask in overweight]
                for group in product(*witness_pools):
                    ban = missed
                    for v in group:
                        ban |= 1 << v
                    conditioned(chosen, ban)
            else:
                conditioned(chosen, missed)
    return best


def direct_feasible(mask, n, extra):
    """Evaluate every original implication, without classifying the vertex weights."""
    parents = [0]*n + [(1 << n)-1] + [m | (1 << n) for m in extra]
    return all(not p or mask & p != p or mask & (1 << v) for v,p in enumerate(parents))


def all_weights(weights):
    table = [0]
    for w in weights:
        table.extend([val + w for val in table])
    return table


def check():
    rng = Random(5167319)
    counts = {name:[0,0,None] for name in ("fitting","general","exceptions","bipartite","cheap_high_rank")}
    structures = 0

    def compare(inputs, z, outputs, extra, cap, rank, model, eps=None, left=None, name=None, feasible=None):
        weights = tuple(inputs) + (z,) + tuple(outputs)
        n = len(inputs)
        if feasible is None:
            feasible = [s for s in range(1 << len(weights)) if direct_feasible(s, n, extra)]
        table = all_weights(weights)
        optimal = max(table[s] for s in feasible if table[s] <= cap)
        sol = pack(inputs,z,outputs,extra,cap,rank,model=model,epsilon=eps,left=left)
        actual = table[sol]
        assert direct_feasible(sol,n,extra) and actual <= cap
        rho = (1-eps if eps is not None else
               Fraction(rank,2*rank-1) if model=="general" else Fraction(3*rank-1,4*rank-2))
        assert actual >= rho * optimal, (weights,extra,cap,rho,actual,optimal)
        rec = counts[name or model]
        rec[0] += 1
        rec[1] += int(actual < optimal)
        if optimal:
            ratio = Fraction(actual,optimal)
            rec[2] = ratio if rec[2] is None else min(rec[2],ratio)

    for total in range(1,7):
        for n in range(total):
            m = total - n - 1
            masks = [s for s in range(1 << n) if s.bit_count() <= 2]
            for extra in product(masks,repeat=m):
                structures += 1
                fea = [s for s in range(1 << total) if direct_feasible(s,n,extra)]
                for ws in ((1,)*total, tuple(1+i%4 for i in range(total)), tuple(rng.randint(1,14) for _ in range(total))):
                    for cap in range(1, sum(ws)+1):
                        args = (ws[:n],ws[n],ws[n+1:],extra,cap,2)
                        if all(w <= cap for w in ws[n+1:]):
                            compare(*args,"fitting",feasible=fea)
                        else:
                            compare(*args,"general",feasible=fea)
                            compare(*args,"exceptions",feasible=fea)

    for _ in range(600):
        n, m = rng.randint(2,7), rng.randint(1,5)
        rank = rng.choice([2,3,4])
        extra = [sum(1 << i for i in rng.sample(range(n),rng.randint(0,min(rank,n)))) for _ in range(m)]
        ws = [rng.randint(1,55) for i in range(n+m+1)]
        cap = rng.randint(1,sum(ws))
        model = "general" if any(w>cap for w in ws[n+1:]) else "fitting"
        compare(ws[:n],ws[n],ws[n+1:],extra,cap,rank,model)

    for _ in range(240):
        n = rng.randint(3,7)
        cap = rng.randint(40,100)
        large_neighborhood = (1 << n) - 1
        extra = [large_neighborhood] + [sum(1 << i for i in rng.sample(range(n),rng.randint(0,2))) for _ in range(3)]
        outs = [rng.randint(1,cap//6)] + [rng.randint(1,cap) for _ in range(3)]
        compare([rng.randint(1,cap//2) for _ in range(n)],rng.randint(1,cap),outs,extra,cap,2,"fitting",name="cheap_high_rank")

    for _ in range(390):
        n,m = rng.randint(2,7),rng.randint(1,5)
        split = rng.randrange(1,n)
        left = (1 << split)-1
        choices = [0]+[1<<v for v in range(n)]+[(1<<v)|(1<<u) for v in range(split) for u in range(split,n)]
        extra = [rng.choice(choices) for _ in range(m)]
        ws = [rng.randint(1,26) for i in range(n+m+1)]
        cap = rng.randint(1,sum(ws))
        eps = rng.choice([Fraction(1,4),Fraction(1,5),Fraction(1,8)])
        compare(ws[:n],ws[n],ws[n+1:],extra,cap,2,"general",eps,left,"bipartite")

    print("ordered rank-two shapes through six vertices:",structures)
    for name,(tested,strict,worst) in counts.items():
        print(name, "budget tests / suboptimal / lowest observed nonzero-OPT ratio:",tested,strict,worst)

    for rank in (2,3,4):
        for blocks in (4,10,24):
            n=rank*blocks
            alpha=(rank-1)*blocks
            edges=[((1<<rank)-1) << (j*rank) for j in range(blocks)]
            for model,z,cap,y in (("fitting",2*n+alpha,2*n+2*alpha,n+alpha+1),
                                  ("general",n,n+alpha,n+alpha+1)):
                inputs=[1]*n
                outs=[y]*blocks
                sel=pack(inputs,z,outs,edges,cap,rank,model=model)
                val=score(sel,[*inputs,z,*outs])
                assert direct_feasible(sel,n,edges) and val == z + rank - 1
                print("matching family, rank / blocks / model / ratio:",rank,blocks,model,Fraction(val,cap))
    # The unified proof also covers unrestricted rank by omitting every free
    # input when three or more distinct coverage clauses remain.
    rng_unrestricted = Random(278610)
    budget_counts = {}
    for model, guarantee in (("fitting", Fraction(3, 4)), ("general", Fraction(1, 2))):
        examined = suboptimal = 0
        for trial in range(350):
            n, m = rng_unrestricted.randrange(3, 7), rng_unrestricted.randrange(3, 6)
            ins = [rng_unrestricted.randrange(1, 9) for _ in range(n)]
            z = rng_unrestricted.randrange(3, 3*sum(ins) + 1)
            cap = z + rng_unrestricted.randrange(1, sum(ins) + 1)
            if trial % 3 == 0:
                outs = [cap + 1 if model == "general" else cap//2 + 1] * m
                extra = rng_unrestricted.sample(range(1, 1 << n), m)
            else:
                bound = cap + 5 if model == "general" else cap
                outs = [rng_unrestricted.randrange(1, bound+1) for _ in range(m)]
                extra = [rng_unrestricted.randrange(1 << n) for _ in range(m)]
            weights = all_weights(ins + [z] + outs)
            optimal = max(value for mask, value in enumerate(weights)
                          if value <= cap and direct_feasible(mask, n, extra))
            sol = pack(ins, z, outs, extra, cap, None, model=model)
            assert direct_feasible(sol, n, extra)
            assert guarantee*optimal <= weights[sol] <= cap
            examined += 1
            suboptimal += weights[sol] < optimal
        budget_counts[model] = (examined, suboptimal)
    print("unrestricted unified-cover budget comparisons / strictly suboptimal:", budget_counts)
    print("all rank-sensitive checks passed")


if __name__ == "__main__":
    check()
