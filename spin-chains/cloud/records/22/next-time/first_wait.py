"""Continuous positive-order cells, using the finite-trajectory observations saved for both tilts."""
import sys,csv
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial,prod
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'next-shell'))
import verify as v
import tube,spectral
from verify_refined import coarse
from moments import deriv,root_up
clamp=lambda x:max(Q(0),min(Q(1),x))
@lru_cache(None)
def weights(order,sub,kind):
    xs=list(range(1-order//2,order//2+1))
    left,right=Q(sub,8),Q(sub+1,8)
    ws=[]; signs=[]
    for x0 in xs:
        other=[x for x in xs if x!=x0]; den=Q(1,prod(x0-x for x in other))
        ws.append(tube.bernstein([q*den for q in tube.poly_roots(other)],order,left,right))
        signs.append(den*prod(Q(1,2)-x for x in other)>0)
    sgn=1 if prod(Q(1,2)-x for x in xs)>0 else -1
    rem=tube.bernstein([sgn*q/(Q(2)**order*factorial(order)) for q in tube.poly_roots(xs)],order,left,right)
    return xs,ws,signs,rem
@lru_cache(None)
def dd(order,p,kind):
    if kind=='D': return spectral.bound_exact(p,order)
    return deriv(int(p*4),order)[0]
def rnd(x,upper):
    k=10**8
    return Q(-((-x*k).__floor__()) if upper else (x*k).__floor__(),k)
def node(row,d,eps):
    y=Q(row[f'y{d}'])
    zl,zh=max(-1,1-2*y-Q(1,500000)),min(1,1-2*y+Q(1,500000))
    z0=1-2*eps**2;sn=2*eps*v.c.sqrtb(1-eps*eps)[1]
    al=Q(-1) if zl<=-z0 else zl*z0-sn*v.c.sqrtb(1-zl*zl)[1]
    ah=Q(1) if zh>=z0 else zh*z0+sn*v.c.sqrtb(1-zh*zh)[1]
    cmin,cmax=v.b.mixed_coord(row,d,eps)
    return ((rnd(clamp((1-ah)/2),False),rnd(clamp((1-al)/2),True)),(rnd(cmin*cmin/4,False),rnd(cmax*cmax/4,True)))
def interval(rows,theta,p,order,sub,kind,spacing=Q(1,2)):
    xs,ws,sgn,rem=weights(order,sub,kind);m=dd(order,p,kind)*(2*spacing)**order
    L=[-m*f for f in rem];H=[m*f for f in rem]
    for x,wt,pos in zip(xs,ws,sgn):
        a,b=rows[theta+x*spacing][int(kind=='D')]
        if not pos:a,b=b,a
        L=[z+w*a for z,w in zip(L,wt)];H=[z+w*b for z,w in zip(H,wt)]
    return max(0,min(L)),min(Q(1,4) if kind=='D' else 1,max(H))
def entropy(y):
    small=min(y,1-y)
    return v.c.entropy(v.c.floorD(small))[0],v.c.entropy(v.c.ceilD(small))[1]
def Fdet(x):
    l,h=v.c.sqrtb(1-4*x)
    return (v.c.phi(min(Q(1),h))[0],v.c.phi(l)[1])
def deltas(rows,t,p,sub,spacing=Q(1,2),orders=(4,6)):
    # D upper also uses vector-valued, centered 2-copy interpolation with nonnegative endpoint coefficients.
    # Its projector norm is sqrt(D) and ||Psi''||=sqrt(nu_4).
    k=Q(sub,8);end=k+Q(1,8)
    tau=min(max(Q(1,2),k),end)
    M=root_up(spectral.mu_two_copy(p,2)[4])
    a,b=(v.c.sqrtb(rows[w][1][1])[1] for w in (t,t+spacing))
    cap=max((1-x)*a+x*b for x in (k,end))+M*tau*(1-tau)*spacing**2/2
    rr=[]
    for kind in ('y','D'):
        boxes=[interval(rows,t,p,n,sub,kind,spacing) for n in orders]
        l=max(z[0] for z in boxes);h=min(z[1] for z in boxes)
        if kind=='D':h=min(h,cap**2)
        assert l<=h
        rr.append((l,h))
    (l,h),(u,w)=rr
    y1,y2=entropy(l),entropy(h)
    ceiling=v.c.entropy(v.c.D//2)[1] if l<=Q(1,2)<=h else max(y1[1],y2[1])
    return min(y1[0],y2[0])-Fdet(w)[1],ceiling-Fdet(u)[0]
def main():
    data=[v.load(i) for i in (2,1)]
    ts=sorted(data[0]);rad={(i,t):coarse(i,t) for i in (2,1) for t in ts}
    with (here/'first_cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','from','to','G_lower','G_upper'))
        for d in range(15,23):
            rows=[{t:node(db[t],d,rad[i,t]) for t in ts} for db,i in zip(data,(2,1))]
            for t in ts:
                if t<9 or t>50:continue
                for s in range(8):
                    aa,ab=deltas(rows[0],t,Q(1,2),s);ba,bb=deltas(rows[1],t,Q(1,4),s)
                    w.writerow((d,t+Q(s,16),t+Q(s+1,16),v.b.outward(aa-bb,False),v.b.outward(ab-ba,True)))
            print(d,flush=True)
if __name__=='__main__':main()
