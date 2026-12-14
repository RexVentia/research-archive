"""Direct checks of density-gap maps, the balanced-biclique encoding, and cover routines.

Requires Python 3.10+ and verify_rank_thresholds.py in the same directory.
The reference solver evaluates all original predecessor implications, without
using either the reduction formulas or a decomposition into packing branches.
"""

from itertools import combinations, product
from random import Random

from verify_rank_thresholds import (bits, score, all_weights, direct_feasible,
                                   ranked_cover, bipartite_cover)


def reference_masks(n, edges):
    return [s for s in range(1 << (n + len(edges) + 1))
            if direct_feasible(s, n, edges)]


def uniform_gap_check():
    graphs = instances = 0
    for n in range(2,6):
        for r in range(2,min(4,n)+1):
            universe = [sum(1<<v for v in e) for e in combinations(range(n),r)]
            for choice in range(1 << len(universe)):
                edges = [universe[j] for j in bits(choice)]
                alpha = max(s.bit_count() for s in range(1<<n)
                            if all(s & e != e for e in edges))
                feasible = reference_masks(n,edges)
                ins = (1<<n)-1
                # Collapse by the three vertex types, after direct feasibility tests.
                profiles = {((s & ins).bit_count(),(s>>n)&1,(s>>(n+1)).bit_count()) for s in feasible}
                for k in range(n+1):
                    for z,C,y in ((2*n+k,2*n+2*k,n+k+1),(n,n+k,n+k+1)):
                        values = (a+b*z+c*y for a,b,c in profiles)
                        optimum = max(v for v in values if v<=C)
                        assert optimum == z + min(k,alpha)
                        instances += 1
                graphs += 1
    print("rank-specific uniform hypergraphs / capacity-model identities:",graphs,instances)


def biclique_check():
    graphs = targets = yes = 0
    for nl,nr in product(range(1,4),repeat=2):
        n = nl+nr
        cross = [(1<<i)|(1<<(nl+j)) for i in range(nl) for j in range(nr)]
        left,right = (1<<nl)-1,((1<<nr)-1)<<nl
        for g in range(1<<len(cross)):
            missing = [e for j,e in enumerate(cross) if not g & (1<<j)]
            feasible = reference_masks(n,missing)
            for k in range(1,min(nl,nr)+1):
                B = k+1
                C = 3 + 2*(2*k*B+k)
                weights=[2*B]*nl+[2*(B+1)]*nr+[3]+[C-1]*len(missing)
                scores=all_weights(weights)
                exact = {s for s in feasible if scores[s]==C}
                bicliques=set()
                for ls in combinations(range(nl),k):
                    for rs in combinations(range(nr),k):
                        if all(g & (1<<(i*nr+j)) for i in ls for j in rs):
                            bicliques.add((1<<n)|sum(1<<i for i in ls)|sum(1<<(nl+j) for j in rs))
                assert exact == bicliques
                assert all((s&left).bit_count()==(s&right).bit_count()==k for s in exact)
                targets+=1
                yes+=bool(exact)
            graphs+=1
    print("bipartite graphs / balanced targets / positive targets (full certificate sets compared):",graphs,targets,yes)


def cover_check():
    rng=Random(61102026)
    counts={r:0 for r in (2,3,4)}
    cut_tests=0
    for n in range(2,9):
        for _ in range(150):
            r=rng.choice((2,3,4))
            weights=[rng.randint(1,25) for v in range(n)]
            masks=sorted({sum(1<<i for i in rng.sample(range(n),rng.randint(1,min(r,n))))
                          for _ in range(rng.randint(0,12))})
            valid=[s for s in range(1<<n) if all(s&e for e in masks)]
            tau=min(score(s,weights) for s in valid)
            alg=ranked_cover(masks,weights)
            assert alg in valid and score(alg,weights)<=r*tau
            if len(masks)<=2:
                assert score(alg,weights)==tau
            counts[r]+=1
            split=rng.randrange(1,n)
            left=(1<<split)-1
            bip=[e for e in masks if (e&left).bit_count()<=1 and (e&~left).bit_count()<=1]
            cut=bipartite_cover(bip,weights,left)
            allowed=[s for s in range(1<<n) if all(s&e for e in bip)]
            assert cut in allowed and score(cut,weights)==min(score(s,weights) for s in allowed)
            cut_tests+=1
    print("weighted rank-cover tests by rank / exact bipartite cuts:",counts,cut_tests)


if __name__ == "__main__":
    uniform_gap_check()
    biclique_check()
    cover_check()
