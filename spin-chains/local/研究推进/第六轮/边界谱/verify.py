"""Independent rational checks. Sweep the two rows explicitly, without Bethe recurrences."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from collections import defaultdict
import json

def b(l,i):
    return Q(2*i-1,2*l-1)

def f(l,x):
    # Coefficient indexed by a strictly increasing tuple.
    w=Q(1)
    for i,m in enumerate(x):
        t=b(l,i)
        w*=(1-t)*t**(m-(x[i-1]+1 if i else 0))
    return w

def poly(l,eta):
    return sum((f(l,x) for x in combinations((i for i,k in enumerate(eta) if k),l)),Q(0))

def forward(l,q,a,eta):
    # State (auxiliary bit, number of selected sites) carries the weighted prefix sum.
    ds={(a,0):Q(1)}
    for n in eta:
        out=defaultdict(Q)
        for (c,i),w in ds.items():
            for prob,C,N in [(q,c,n),(1-q,n,c)]:
                if i==l:out[C,i]+=w*prob
                else:
                    t=b(l,i)
                    out[C,i]+=w*prob*t
                    if N:out[C,i+1]+=w*prob*(1-t)
        ds=out
    # An auxiliary 1 may be deposited at any unvisited site on the empty half-line.
    t=b(l,l-1)
    return ds.get((0,l),0)+ds.get((1,l),0)+ds.get((1,l-1),0)*(1-q)*(1-t)/(1-q*t)

def double(l,q,eta):
    ds={(0,()):Q(1)}
    for n in reversed(eta):
        out=defaultdict(Q)
        for (a,y),w in ds.items():
            out[a,(n,)+y]+=w*q
            out[n,(a,)+y]+=w*(1-q)
        ds=out
    return sum(w*(1 if not a else (1-3*q)/(1+q))*forward(l,q,a,y) for (a,y),w in ds.items())

def gram(l,m,p):
    @cache
    def C(i,j):
        if i==l or j==m:return p**(l+m-i-j)
        a,c=b(l,i),b(m,j)
        return p*((1-a)*c*C(i+1,j)+a*(1-c)*C(i,j+1)+(1-a)*(1-c)*C(i+1,j+1))/(1-a*c)
    return C(0,0)

def run():
    counts=defaultdict(int)
    for l in range(2,8):
        for x in combinations(range(10),l):
            v=f(l,x)
            lhs=int(0 in x)*v
            for i,j in enumerate(x):
                for k in [j-1,j+1]:
                    if k>=0 and k not in x:
                        lhs+=(v-f(l,x[:i]+(k,)+x[i+1:]))/2
            assert lhs==(1+Q(1,2*l-1))*v
            counts['vacuum_equation']+=1
    for l in range(2,6):
        for mask in range(128):
            eta=tuple((mask>>j)&1 for j in range(7))
            assert forward(l,Q(1,3),0,eta)==0
            assert double(l,Q(2*l-1,2*l+1),eta)==-Q(l-1,l)*poly(l+1,eta)
            counts['kernel_and_raising']+=1
    for p in map(Q,['1/2','1/4','2/7','3/5']):
        assert gram(2,2,p)==p*p and gram(2,3,p)==p**3
        assert gram(3,3,p)==p**3*(3*p+1)/4
        counts['gram_triples']+=1
    print(json.dumps(dict(counts),indent=2))
if __name__=='__main__':run()
