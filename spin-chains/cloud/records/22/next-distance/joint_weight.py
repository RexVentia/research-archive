"""Off-curve spectrum: use f(K)R Ω and exact weighted Gram matrices."""
from curve_weight import F,np,solve
import sys

def weights(k,p,delta=None):
    n=k+2;ix=np.arange(1<<n)
    perms=[ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    def h(v):
        out=2*(ix&1)*v
        for perm in perms:out=out+v-v[perm]
        return out
    w=np.array([p.numerator**int(x).bit_count()*(p.denominator-p.numerator)**(n-int(x).bit_count()) for x in ix],dtype=object)
    u=np.array([int((x&3)==3) for x in ix],dtype=object)
    cols=[u]
    for j in range(k):cols.append(h(cols[-1]))
    weighted=[w*x for x in cols];b=[F(int(sum(y)),p.denominator**n) for y in weighted]
    mat=[[F(int(y@x),p.denominator**n) for x in cols] for y in weighted]
    if delta is not None:
        ordinary=[np.ones(len(ix),dtype=object)]
        for _ in range(k):ordinary.append(h(ordinary[-1]))
    results=[]
    for j in range(1,k+2):
        sol=solve([r[:j] for r in mat[:j]],b[:j])
        value=sum(a*x for a,x in zip(b,sol))
        if delta is None:
            results.append(value)
        else:
            # Integer common denominator keeps the dot product fast at a fine margin.
            from math import lcm,isqrt
            factor=lcm(*(x.denominator for x in sol))
            fvec=sum(x*int(v*factor) for x,v in zip(ordinary,sol))
            second=F(int(w@(fvec*fvec)),p.denominator**n*factor**2*9)
            scale=10**15
            cup=F(isqrt(second.numerator*scale*scale//second.denominator)+1,scale)
            results.append((value,max(F(0),value-delta*cup)**2/value,cup))
    return results
if __name__=='__main__':
    k=int(sys.argv[1]) if len(sys.argv)>1 else 8
    if len(sys.argv)>2:
        d=F(sys.argv[2])
        for p in [F(1,2),F(1,4)]:
            res=weights(k,p,d)
            for i,(val,pr,cu) in enumerate(res):
                print(p,i,"delta",d,"probability lower",float(pr),"C",float(cu),flush=True)
        sys.exit()
    for p in [F(1,2),F(1,4)]:
        vs=weights(k,p)
        print(p,[(i,round(float(v),8)) for i,v in enumerate(vs)])
        print('final exact',vs[-1])
