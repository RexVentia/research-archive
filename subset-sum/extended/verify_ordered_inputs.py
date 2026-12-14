"""Ordered neighborhoods: exact rational interval rounding and last-omission DP.

Verification uses only the Python standard library. Its exact Bland simplex is
for small certificates; the polynomial-time theorem uses a polynomial-time LP
algorithm. The single-interval DP below implements score scaling with exact
original costs, including in the circular case.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random

from verify_rank_thresholds import bits, score, pack, direct_feasible, all_weights


def cover_relaxation(edges, weights, order):
    """Solve the dual packing LP exactly and recover a certified fractional cover."""
    m, n = len(edges), len(order)
    rows = []
    for i,v in enumerate(order):
        coeff = [int(bool(e & (1<<v))) for e in edges] + [int(j==i) for j in range(n)]
        rows.append(list(map(Q,coeff + [weights[v]])))
    obj = [Q(-1)]*m + [Q(0)]*(n+1)
    basis = list(range(m,m+n))
    while True:
        entering = next((j for j,c in enumerate(obj[:-1]) if c<0),None)
        if entering is None:
            break
        i = min((i for i,row in enumerate(rows) if row[entering]>0),
                key=lambda i:(rows[i][-1]/rows[i][entering],basis[i]))
        pivot = rows[i][entering]
        rows[i] = [v/pivot for v in rows[i]]
        for j,row in enumerate(rows):
            if j!=i and row[entering]:
                a = row[entering]
                rows[j] = [x-a*y for x,y in zip(row,rows[i])]
        a = obj[entering]
        obj = [x-a*y for x,y in zip(obj,rows[i])]
        basis[i] = entering
    x = obj[m:m+n]
    y = [Q(0)]*m
    for i,b in enumerate(basis):
        if b<m:
            y[b]=rows[i][-1]
    assert all(t>=0 for t in x+y)
    assert all(sum(t for v,t in zip(order,x) if e & (1<<v))>=1 for e in edges)
    assert all(sum(t for e,t in zip(edges,y) if e & (1<<v))<=weights[v] for v in order)
    assert sum(weights[v]*t for v,t in zip(order,x)) == sum(y) == obj[-1]
    return x, obj[-1]


def interval_cover(edges, weights, order, d):
    if not edges:
        return 0
    x,opt = cover_relaxation(edges,weights,order)
    prefix=[Q(0)]
    for t in x:
        prefix.append(prefix[-1]+min(1,d*t))
    for e in edges:
        mass=[]
        prev=False
        for i,v in enumerate(order):
            used=bool(e & (1<<v))
            if used:
                if not prev:
                    mass.append(Q(0))
                mass[-1]+=x[i]
            prev=used
        assert len(mass)<=d and max(mass)*d>=1
    endpoints=sorted({Q(0),Q(1),*(s%1 for s in prefix)})
    best=None
    for a,b in zip(endpoints,endpoints[1:]):
        shift=(a+b)/2
        mask=sum(1<<v for v,p,q in zip(order,prefix,prefix[1:])
                 if (q-shift)//1 > (p-shift)//1)
        pair=score(mask,weights),mask
        assert all(mask&e for e in edges)
        if best is None or pair<best:
            best=pair
    assert best[0]<=d*opt
    return best[1]


def last_omission(n, extra, costs, profits, cap, eps=None, circular=False):
    nv=len(costs)
    pred=[0]*n+[(1<<n)-1]+[(1<<n)|e for e in extra]
    if sum(costs)<=cap:
        return (1<<nv)-1
    forbidden=0
    for v in range(nv):
        s=1<<v
        for j,p in enumerate(pred):
            if p and s & p == p:
                s |= 1<<j
        if score(s,costs)>cap:
            forbidden |= 1<<v
    maximum=max((p for v,p in enumerate(profits) if not forbidden & (1<<v)), default=0)
    if maximum==0:
        return 0
    units = list(profits) if eps is None else [
        0 if forbidden & (1<<v) else p*nv*eps.denominator//(eps.numerator*maximum)
        for v,p in enumerate(profits)]
    def keep(out,key,c,s):
        if c<=cap and (key not in out or c<out[key][0]):
            out[key]=c,s
    def step(table,v,omit,select):
        nxt={}
        for (state,q),(c,s) in table.items():
            new=omit(state)
            if new is not None:
                keep(nxt,(new,q),c,s)
            if not forbidden & (1<<v):
                new=select(state)
                if new is not None:
                    keep(nxt,(new,q+units[v]),c+costs[v],s|(1<<v))
        return nxt
    def best_of(table):
        if not table:
            return 0
        key=max(table, key=lambda k:k[1])
        return table[key][1]
    identity=lambda j:j
    off={(not n,0):(0,0)}
    for v in range(nv):
        if v!=n:
            off=step(off,v,(lambda j:True) if v<n else identity,identity)
    best=best_of({k:v for k,v in off.items() if k[0]})
    if not n or forbidden & (1<<n):
        return best
    for cut in (range(n) if circular else [None]):
        order=list(range(n)) if cut is None else [(cut+t)%n for t in range(1,n)]
        table={(-1,units[n]):(costs[n],1<<n)}
        ending=[[] for _ in order]
        for j,e in enumerate(extra,n+1):
            if e==0:
                table=step(table,j,lambda s:None,identity)
            elif cut is not None and e & (1<<cut):
                table=step(table,j,identity,identity)
            else:
                idx=[i for i,v in enumerate(order) if e & (1<<v)]
                assert idx==list(range(idx[0],idx[-1]+1))
                ending[idx[-1]].append((idx[0],j))
        for i,v in enumerate(order):
            table=step(table,v,lambda j:i,identity)
            for left,y in ending[i]:
                table=step(table,y,lambda j:j if j>=left else None,identity)
        sol=best_of(table)
        if score(sol,profits)>score(best,profits):
            best=sol
    return best


def runs(s,n,circular):
    if not s:
        return 0
    if circular and s==(1<<n)-1:
        return 1
    rot=s<<1
    if circular and n:
        rot |= s>>(n-1)
    return (s & ~rot).bit_count()


def check():
    rng=Random(829016)
    cases=exact=approx=strict=0
    for circular in (False,True):
        for n in range(6):
            choices=[s for s in range(1<<n) if runs(s,n,circular)<=1]
            for extra in product(choices,repeat=2):
                nv=n+3
                feasible=[s for s in range(1<<nv) if direct_feasible(s,n,extra)]
                for _ in range(2):
                    costs=[rng.randint(1,16) for _ in range(nv)]
                    profits=costs if not _ else [rng.randint(0,25) for _ in range(nv)]
                    cs,ps=all_weights(costs),all_weights(profits)
                    for cap in (max(1,sum(costs)//3),max(1,sum(costs)//2)):
                        opt=max(ps[s] for s in feasible if cs[s]<=cap)
                        for eps in (None,Q(1,3)):
                            sol=last_omission(n,extra,costs,profits,cap,eps,circular)
                            assert sol in feasible and cs[sol]<=cap
                            assert ps[sol] >= (1-(eps or 0))*opt
                            if eps:
                                approx+=1
                                strict+=ps[sol]<opt
                            else:
                                exact+=1
                cases+=1
    print("linear/circular one-interval ordered shapes / exact budgets / scaled budgets / strictly inexact scaled:",cases,exact,approx,strict)
    subset_totals = 0
    for size in range(1, 5):
        for items in product(range(1, 5), repeat=size):
            usual = set(all_weights(items))
            extra = [1] * size
            costs = [1, 1] + [2*a for a in items]
            possible = {score(s, costs) for s in range(1 << (size+2))
                        if direct_feasible(s, 1, extra)}
            for target in range(max(items), sum(items)+1):
                assert (target in usual) == (2*target in possible)
                subset_totals += 1
    print("single-input exact-fill equivalence / budget comparisons:", subset_totals)
    geometry=wide=app=nonoptimal=0
    for _ in range(500):
        n=rng.randint(4,8)
        d=rng.choice([2,3])
        ws=[rng.randint(1,24) for i in range(n)]
        pool=[s for s in range(1,1<<n) if runs(s,n,False)<=d]
        es=rng.sample(pool,rng.randint(1,8))
        mask=interval_cover(es,ws,list(range(n)),d)
        tau=min(score(s,ws) for s in range(1<<n) if all(s&e for e in es))
        assert all(mask&e for e in es) and score(mask,ws)<=d*tau
        geometry+=1
        wide+=any(e.bit_count()>d for e in es)
    for _ in range(450):
        n=rng.randint(4,7)
        d=rng.choice([2,3])
        pool=[s for s in range(1,1<<n) if runs(s,n,True)<=d]
        extra=rng.sample(pool,rng.randint(3,6))
        inp=[rng.randint(1,8) for i in range(n)]
        z=rng.randint(sum(inp),3*sum(inp))
        cap=z+rng.randint(1,sum(inp))
        model=rng.choice(["general","fitting"])
        outs=[rng.randint(cap//3,cap if model=="fitting" else cap+8) for e in extra]
        sol=pack(inp,z,outs,extra,cap,d,model=model,interval_cover=interval_cover)
        weights=inp+[z]+outs
        scores=all_weights(weights)
        opt=max(a for s,a in enumerate(scores) if a<=cap and direct_feasible(s,n,extra))
        rho=Q(d,2*d-1) if model=="general" else Q(3*d-1,4*d-2)
        assert direct_feasible(sol,n,extra) and scores[sol]<=cap and scores[sol]>=rho*opt
        nonoptimal+=scores[sol]<opt
        app+=1
    print("certified weighted interval LPs / families containing an edge larger than d:",geometry,wide)
    print("ordered packing budget comparisons / strictly suboptimal:",app,nonoptimal)


if __name__=="__main__":
    check()
