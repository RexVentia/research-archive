"""Rational projection onto short joint energy–charge Krylov vectors."""
from curve_weight import F,np
import sys

def enclosure(k):
    n=k+2;idx=np.arange(1<<n)
    field=2*(idx&1)
    perms=[idx^((((idx>>j)^(idx>>(j+1)))&1)*(3<<j)) for j in range(n-1)]
    def op(j,v):return field*v if j==0 else v-v[perms[j-1]]
    def h(v):
        out=field*v
        for pm in perms:out=out+v-v[pm]
        return out
    def rem(v):
        q=6*(op(0,v)+op(1,v))-6*op(0,op(1,op(0,v)))
        for j in range(n-1):
            def a(w):return op(j,w)
            def b(w):return op(j+1,w)
            def y(w):return b(w)+(op(j+2,w) if j+2<n else 0)
            q=q-a(a(b(v)))+2*a(b(a(v)))-b(a(a(v)))
            q=q+2*(y(y(a(v)))-2*y(a(y(v)))+a(y(y(v))))
        hv=h(v);h2=h(hv)
        return q-2*h(h2)+6*h2+2*hv
    seed=(idx&3==3).astype(object)
    cols=[]
    for ell in range(k//3+1):
        v=seed
        for i in range(k-3*ell+1):
            cols.append(v)
            if i<k-3*ell:v=h(v)
        if ell<k//3: seed=rem(seed)
    for p in [F(1,2),F(1,4)]:
        den=p.denominator**n
        weights=np.array([p.numerator**int(x).bit_count()*(p.denominator-p.numerator)**(n-int(x).bit_count()) for x in idx],dtype=object)
        gram=[]
        for i,v in enumerate(cols):
            w=v*weights
            gram.append([F(int(w@z),den) for z in cols]+[F(int(w.sum()),den)])
        gram.append([row[-1] for row in gram]+[F(1)])
        rank=0
        for j in range(len(cols)):
            d=gram[j][j]
            if d==0:continue
            assert d>0;rank+=1
            for i in range(j+1,len(gram)):
                x=gram[i][j]/d
                for z in range(j+1,len(gram)):gram[i][z]-=x*gram[j][z]
        val=1-gram[-1][-1]
        print(p,len(cols),rank,val,float(val),flush=True)
if __name__=='__main__':enclosure(int(sys.argv[1]))
