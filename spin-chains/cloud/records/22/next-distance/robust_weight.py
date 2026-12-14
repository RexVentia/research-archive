"""Rational witnesses for a nonzero width around the spectral curve."""
from curve_weight import F,np,solve
from energy import sqceil
import sys

def search(k,p,thresholds):
    n=k+2;ix=np.arange(1<<n)
    perms=[ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    def h(v):
        out=2*(ix&1)*v
        for perm in perms:out=out+v-v[perm]
        return out
    w=np.array([p.numerator**int(x).bit_count()*(p.denominator-p.numerator)**(n-int(x).bit_count()) for x in ix],dtype=object)
    den=p.denominator**n
    def gram(seed):
        cols=[seed]
        for _ in range(k):cols.append(h(cols[-1]))
        ys=[w*x for x in cols]
        return [[F(int(y@x),den) for x in cols] for y in ys],[F(int(y.sum()),den) for y in ys]
    G,b=gram((ix&3==3).astype(object))
    B,_=gram(np.ones(len(ix),dtype=object));B=[[x/9 for x in r] for r in B]
    best={t:(F(0),None) for t in thresholds}
    def form(M,x):return sum(y*sum(z*v for z,v in zip(row,x)) for y,row in zip(x,M))
    for a in range(-8,3):
        for c in (1,3):
            lam=c*F(10)**a
            x=solve([[g+lam*r for g,r in zip(gr,br)] for gr,br in zip(G,B)],b)
            bval=sum(z*y for z,y in zip(b,x));cv=sqceil(form(B,x));denom=form(G,x)
            for t in thresholds:
                lower=max(F(0),bval-t*cv)**2/denom
                if lower>best[t][0]:best[t]=(lower,lam)
    for t,(v,lam) in best.items():
        # Exact downward grid.
        print(p,'width',t,'lambda',lam,'lower>=',int(v*10**8)/10**8)
if __name__=='__main__':
    k=int(sys.argv[1]) if len(sys.argv)>1 else 10
    for p in [F(1,2),F(1,4)]:search(k,p,[F(1,1000),F(1,100),F(1,20),F(1,10)])
