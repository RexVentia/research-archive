"""Recover small tube margins using outward Bernsteins for non-uniform stencils."""
from cells import *
from echo import product_bound
from spectral import bound_exact
@cache
def variable_basis(k,xs):
    order=len(xs);left,right=F(k,8),F(k+1,8);weights=[];signs=[]
    for y in xs:
        others=[x for x in xs if x!=y];q=F(1,prod(y-x for x in others))
        weights.append(bernstein([v*q for v in poly_roots(others)],order,left,right));signs.append(q*prod(F(1,2)-x for x in others)>0)
    sg=1 if prod(F(1,2)-x for x in xs)>0 else -1
    bound={2:4,4:16,6:150,8:1968}[order]
    rem=bernstein([F(v*sg)*bound/(factorial(order)*4**order) for v in poly_roots(xs)],order,left,right)
    return weights,signs,rem

def low(nodes,t,d,k,xs):
    ww,sg,rem=variable_basis(k,xs);res=[-v for v in rem]
    for x,w,pos in zip(xs,ww,sg):
        lo,hi=nodes[t+F(x,4),d];z=lo if pos else hi;res=[v+h*z for v,h in zip(res,w)]
    return min(res)

def improve(start,n,ss,ra,rb):
    a=getrows(2,ss,ra,n);b=getrows(1,ss,rb,n);ts=sorted(set(a)&set(b));end=ts[-1];dmax=max(j for j in range(24) if (2*j+1)**2<=16*end)+1
    cut=product_bound(n,dmax,end.__ceil__(),F(1,2))
    def down(x):return F((x*10**10).__floor__(),10**10)
    @cache
    def node(t,d):
        rs={2:(a[t],node_radius(a[t],2,ss,n,t,start)),1:(b[t],node_radius(b[t],1,ss,n,t,start))};l,h=calc(rs,d,cut);return down(l),-down(-h)
    class Table:
        def __getitem__(self,key):return node(*key)
    nodes=Table();stencils=[(0,1)]
    for i in (1,2,3,4,5):
        stencils.append((-i,0,1,1+i))
        for j in (i+1,i+3,i+5):
            stencils.append((-j,-i,0,1,1+i,1+j))
            for z in (j+2,j+5):stencils.append((-z,-j,-i,0,1,1+i,1+j,1+z))
    with (folder/f'cells_{start}.csv').open() as fh:rows=list(csv.DictReader(fh))
    with (folder/f'enhanced_{start}.csv').open('w') as fh:
        w=csv.writer(fh);w.writerow(rows[0]);
        for r in rows:
            l,h=F(r['left']),F(r['right']);base=F(r['m_lower']);bound=base
            if base<F(1,250):
                t=F((4*l).__floor__(),4);k=int(32*(l-t));ds=range(int(r['first']),int(r['last'])+1)
                viable=[xs for xs in stencils if t+F(xs[0],4)>=ts[0] and t+F(xs[-1],4)<=ts[-1]]
                results=[]
                for d in ds:
                    z=base
                    for xs in viable:
                        z=max(z,low(nodes,t,d,k,xs))
                        if z>=F(1,250):break
                    results.append(z)
                bound=min(results)
            w.writerow([l,h,r['first'],r['last'],outward(bound,False)])
    print(start,end,flush=True)
if __name__=='__main__':
    assert sum(bound_exact(p,2) for p in (F(1,2),F(1,4)))<4
    improve(*map(int,sys.argv[1:]))
