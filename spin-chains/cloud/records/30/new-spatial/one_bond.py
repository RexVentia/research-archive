"""Exact finite-dimensional certificates for the edge-bond observation theorem."""
from itertools import product
import sympy as s

def mats(n, k):
    xs=[x for x in product(range(2),repeat=n) if sum(x)==k]
    idx={x:i for i,x in enumerate(xs)}
    K=s.diag(*[x[0] for x in xs])
    eye=s.eye(len(xs))
    for j in range(n-1):
        sw=s.zeros(len(xs))
        for i,x in enumerate(xs):
            y=list(x)
            y[j],y[j+1]=y[j+1],y[j]
            sw[idx[tuple(y)],i]=1
        bond=(eye-sw)/2
        if j==0:
            h=bond
        K+=bond
    return xs,K,h

def expected(xs,n,k):
    if k in (0,n):return s.ones(1,1)
    if k not in (1,n-1):return s.zeros(len(xs),0)
    tag=int(k==1)
    w=[1,1]
    for j in range(2,n):w.append(-w[-2] if k==1 else 4*w[-1]-w[-2])
    return s.Matrix([w[x.index(tag)] for x in xs])

# Only the n=4 certificate is needed for the all-n induction. Higher n are
# independent checks. Test spectral gap 1/400 against the Gram restricted
# to its exact range at n=4 using polynomial real-root isolation.
for n in range(4,8):
    for k in range(n+1):
        xs,K,A=mats(n,k)
        dark=expected(xs,n,k)
        tests=[A]
        for j in range(1,n-1):
            A=K*A-A*K
            tests.append(A)
        mat=tests[0].col_join(s.Matrix.vstack(*tests[1:]))
        assert mat*dark==s.zeros(mat.rows,dark.cols)
        assert mat.rank()+dark.cols==len(xs)
        if n==4:
            pol=(mat.T*mat).charpoly().as_poly()
            for (lo,hi),mul in pol.intervals(eps=s.Rational(1,10000000)):
                assert (lo==0==hi) or lo> s.Rational(1,400)
                if lo>0 and k in (1,2,3):
                    print('n=4, particles',k,'positive Gram eigenvalue in',float(lo),float(hi))
    print('verified prefix length',n,flush=True)
