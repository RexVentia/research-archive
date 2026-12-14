"""Independent costs & profits: cost-minimizing scaled-profit DP with witnesses.

Run next to verify_planar.py using Python 3.10+. Cost/profit arrays list the
inputs first, then the outputs, and finally the common center. Optimality is
checked independently by testing every subset against its direct predecessors.
"""
from fractions import Fraction
from itertools import product
from math import ceil
from random import Random
from collections import defaultdict

from verify_planar import reduction_bags, input_layers, weight_table, grid


def parents(r, extra):
    center = r + len(extra)
    return [0]*r + [(1 << center) | s for s in extra] + [(1 << r)-1]


def feasible(mask, pred):
    return all(not p or mask & p != p or mask & (1 << i) for i, p in enumerate(pred))


def keep(table, key, value, mask, cap):
    if value <= cap and (key not in table or value < table[key][0]):
        table[key] = value, mask


def global_scale(r, extra, cost, profit, cap, eps):
    """A failed singleton closure leaves a forbidden vertex in the dependency graph."""
    pred = parents(r, extra)
    n = len(cost)
    order = [*range(r), n-1, *range(r, n-1)]
    forbidden = 0
    for j in range(n):
        closed = 1 << j
        for i in order:
            if pred[i] and closed & pred[i] == pred[i]:
                closed |= 1 << i
        if sum(w for i,w in enumerate(cost) if closed & (1 << i)) > cap:
            forbidden |= 1 << j
    maximum = max((p for i,p in enumerate(profit) if not forbidden & (1 << i)),default=0)
    if not maximum:
        return [0]*n, forbidden, 0
    numer, denom = eps.numerator * maximum, 2*n*eps.denominator
    return [0 if forbidden & (1 << i) else p*denom//numer for i,p in enumerate(profit)], forbidden, maximum


def off_best(r, cost, scaled, cap, forbidden):
    table = {(not r,0):(0,0)}
    for i in range(len(cost)-1):
        nxt = {}
        for (miss,p),(w,mask) in table.items():
            keep(nxt, (miss or i<r,p),w,mask,cap)
            if not forbidden & (1 << i):
                keep(nxt,(miss,p+scaled[i]),w+cost[i],mask | (1<<i),cap)
        table = nxt
    return max((p, -w, mask) for (miss,p),(w,mask) in table.items() if miss)[2]


def on_best(r, extra, cost, scaled, cap, frozen, forbidden):
    """3-state output-bag DP; exact costs and actual selected masks are retained."""
    center = len(cost)-1
    if forbidden & (1 << center):
        return None
    budget = cap-cost[center]
    free, order, bags, children, owned = reduction_bags(r, extra, frozen)
    sep, result = {}, {}
    for owner in [*order,None]:
        bag = bags.get(owner,())
        table = {}
        for a in product((0,1),repeat=len(bag)):
            selected = sum(1<<v for v,t in zip(bag,a) if t)
            if not selected & forbidden:
                table[selected,0] = {0:(0,0)}
        for child in children[owner]:
            groups = defaultdict(list)
            for (s,witness), child_dp in result[child].items():
                groups[s].append((witness,child_dp))
            combined = defaultdict(dict)
            for (s,parent_seen),dp in table.items():
                for child_seen,child_dp in groups[s & sep[child]]:
                    nxt = combined[s, parent_seen | child_seen]
                    for p,(w,x) in dp.items():
                        for cp,(cw,cx) in child_dp.items():
                            keep(nxt,p+cp,w+cw,x|cx,budget)
            table = combined
        if owner is None:
            dp = table.get((0,0),{})
            return (dp[max(dp)][1] | (1<<center)) if dp else None
        merged = defaultdict(dict)
        v_bit = 1 << owner
        for (s,seen), dp in table.items():
            for i,y in owned[owner]:
                if not s & ((1<<i)|(1<<y)):
                    seen |= 1<<y
            if owner >= r and not ((s | seen) & v_bit) and owner not in free:
                continue
            nxt = merged[s & ~v_bit,seen & ~v_bit]
            include = s & v_bit
            for p,(w,x) in dp.items():
                keep(nxt,p+(scaled[owner] if include else 0),
                     w+(cost[owner] if include else 0),x|include,budget)
        sep[owner] = sum(1<<v for v in bag if v!=owner)
        result[owner] = merged


def check_one(r, extra, cost, profit, cap, eps):
    pred = parents(r,extra)
    costs, profits = weight_table(cost), weight_table(profit)
    possible = [x for x,w in enumerate(costs) if w<=cap and feasible(x,pred)]
    optimum = max(profits[x] for x in possible)
    scaled, forbidden, peak = global_scale(r,extra,cost,profit,cap,eps)
    allowed_mask = 0
    for x in possible:
        allowed_mask |= x
    assert allowed_mask == ((1<<len(cost))-1) ^ forbidden
    scaled_sums = weight_table(scaled)
    assert sum(scaled) <= 2*len(cost)**2/eps and peak <= optimum
    if not peak:
        assert optimum == 0
        return 0, 0, 1, forbidden.bit_count(), 0
    center_bit = 1<<(len(cost)-1)
    layers = input_layers(r,extra)
    q = ceil(2/eps)
    sol = off_best(r,cost,scaled,cap,forbidden)
    proposals = [sol]
    subsets = [m for m in possible if not m & center_bit]
    best_scaled = max(scaled_sums[m] for m in subsets)
    assert scaled_sums[sol] == best_scaled
    assert costs[sol] == min(costs[m] for m in subsets if scaled_sums[m] == best_scaled)
    genuine = 0
    for j in range(q):
        frozen = sum(1<<i for i,l in enumerate(layers) if l%q==j)
        fixed = [x for x in possible if x & center_bit and not x & frozen]
        answer = on_best(r,extra,cost,scaled,cap,frozen,forbidden)
        if not fixed:
            assert answer is None
            continue
        assert answer in fixed
        best_scaled = max(scaled_sums[m] for m in fixed)
        mincost = min(costs[m] for m in fixed if scaled_sums[m] == best_scaled)
        assert scaled_sums[answer] == best_scaled and costs[answer] == mincost
        genuine += profits[answer] < max(profits[x] for x in fixed)
        proposals.append(answer)
    assert all(x in possible for x in proposals)
    achieved = max(profits[m] for m in proposals)
    assert achieved >= (1-eps)*optimum
    return q, genuine, 0, forbidden.bit_count(), int(achieved<optimum)


def check():
    rng = Random(19680821)
    count = 0
    totals = [0]*5
    def run(r,extra,cost,profit,cap,eps=Fraction(1,2)):
        nonlocal count
        output = check_one(r,extra,cost,profit,cap,eps)
        count+=1
        for i,val in enumerate(output):
            totals[i]+=val
    # Through five leaves all such bipartite graphs are planar.
    shapes = 0
    for leaves in range(6):
        for r in range(leaves+1):
            for extra in product(range(1<<r),repeat=leaves-r):
                shapes+=1
                for j in range(2):
                    cost = [rng.randrange(1,13) for _ in range(leaves+1)]
                    profit = [rng.choice([0,0,5,16,62,101,102]) for _ in cost]
                    cap = rng.randrange(1,1+sum(cost))
                    run(r,extra,cost,profit,cap,Fraction(1,2+j))
    # Genuine rounding collisions: similar large profits but dissimilar sizes.
    for extra in [[1,2,3],[3,6,5],[0,1,7]]:
        for _ in range(8):
            r=3
            cost=[rng.randint(1,11) for _ in range(r+len(extra)+1)]
            profit=[10000+rng.randrange(40) for _ in cost]
            run(r,extra,cost,profit,sum(cost)//2)
    # A 3x4 grid and large numbers, zero optimum, zero profits, ties, overloaded closures.
    for _ in range(4):
        r,extra=grid(3,4)
        cost=[rng.randint(1,20) for j in range(13)]
        profit=[rng.choice((0,10**50,10**50+1)) for j in range(13)]
        run(r,extra,cost,profit,sum(cost)//3)
    run(1,[0],[2,3,4],[0,0,0],5)
    run(1,[0],[2,3,4],[1,0,10**80],5)
    run(0,[0,0],[2,3,6],[1,0,10**80],7)
    run(2,[1,2],[1,2,4,5,1],[0,2,3,3,2],3)
    assert totals[1] and totals[2] and totals[3] and totals[4]
    print("Planar split-order shapes (0--5 leaves):",shapes)
    print("Independent cost/profit instances / shifts / strictly inexact profit rounding",
          "/ zero optimum / infeasible item occurrences / strictly inexact final answers:",
          count,*totals)


if __name__ == "__main__":
    check()
