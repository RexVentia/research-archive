"""Joint spherical cap certificate. Floating point only selects trial parameters."""
from pathlib import Path
import sys
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第八轮/原频差'))
from verify import *
from moments import raw
em=[(2,F(1,12)),(4,F(1,720)),(6,F(1,30240)),(8,F(1,1209600)),(10,F(1,47900160)),(12,F(691,2730*479001600))]
@cache
def bounds(side):
    return [[up(sum(comb(n,j)*sqrt_up(m[2*j]*m[2*n-2*j]) for j in range(n+1))) for n in range(13)] for m in raw(2 if side=='A' else 1)]
@cache
def der(side,P):
    c,a,b,h,l=P
    two,four=bounds(side)
    out=[abs(c)+abs(a)+abs(b)+abs(h)+abs(l),max(abs(a),abs(a+2*b))+max(abs(h),abs(h+2*l))]
    return out+[up((2*abs(a)+abs(h))*two[n]+(abs(b)*F(10,3)+abs(l))*four[n]) for n in range(2,13)]
eps=F('1e-5')
def clip(x):return max(F(0),min(x,F(1)))
def cap(r):
    z,u,e,v=map(F,(r['z'],r['u'],r['e'],r['v']))
    if e>=F('.7') or v>=1:return None
    zs,us=clip(z-eps),clip(u-eps)
    zs2,us2=clip(z+eps)**2,clip(u+eps)**2
    ms2=clip(1-zs*zs-us*us)
    h=1-2*e*e
    # Coordinates of the exact center bounded from above in square.
    def lo_sq(x):
        return max(F(0),sqrt_up(x)*h-F(1,10**40)-2*e*sqrt_up((1-e*e)*(1-x)))**2
    zlo=rd(lo_sq(zs*zs));zhi=1-rd(lo_sq(1-zs2))
    tlo=rd(lo_sq(1-ms2));thi=1-rd(lo_sq(clip(1-zs2-us2)))
    assert zlo<=zhi and tlo<=thi
    return (zs2,us2,ms2),h*h,v,(zlo,zhi),(tlo,thi)
def dual(P,c):
    C,A,B,H,Lz=P
    w,hh,v,(zl,zh),(tl,th)=c
    assert B<=0 and Lz<=0
    # Move the observable from half-line to finite chain by Lipschitz continuity.
    pad=4*v*(max(abs(A),abs(A+2*B))+max(abs(H),abs(H+2*Lz)))
    C-=B*tl*th+Lz*zl*zh+pad
    a=A+B*(tl+th);h=H+Lz*(zl+zh)
    t=(a+h,a,F(0));m=min(t);s=[float(x-m) for x in t]
    # maximize hh/sum w_i/(s_i+x) - x over x>0. Any rational x works.
    f,g,k=map(float,w);p,q,r=s;z=float(hh)
    l,b=0.,1e5
    for _ in range(65):
        x=(l+b)/2
        den=f/(p+x)+g/(q+x)+k/(r+x)
        slope=z*(f/(p+x)**2+g/(q+x)**2+k/(r+x)**2)-den**2
        if slope>0:l=x
        else:b=x
    y=up(F(b))
    return rd(C+m-y+hh/sum(wi/(ti-m+y) for wi,ti in zip(w,t)))
@cache
def read():
    rows={};caps={}
    with (D/'components.csv').open() as f:
        for r in csv.DictReader(f):
            d=int(r['d']);i=int(2*F(r['t']))
            rows[d,i]=tuple(F(r[k]) for k in 'AZ2 AM BZ2 BY BR2'.split())
    with (HERE/'centers.csv').open() as f:
        for r in csv.DictReader(f):
            c=cap(r)
            if c is not None:caps.setdefault((int(r['d']),int(r['i']),r['side']),[]).append(c)
    return rows,caps
knots=[0,8,14,19,24,29,34,39,45,52,60,70,80,92,105,120,134,142,149,156,165,180,196]
def node(side,p,row,caps):
    return rd(max([lower(side,p,row)]+[dual(p,c) for c in caps]))
@cache
def knot(d,side,i):
    rows,caps=read()
    row=rows[d,i];cs=caps.get((d,i,side),[])
    x,y=choose(side,[row],[1.])
    if side=='A' and cs:
        q=min(96,round(100*(1-row[1])))
        choices=[(x,y)]+[(F(v,100),F(0)) for v in range(max(5,q-12),min(97,q+3),3)]
        def merit(a):
            p=coeff(side,*a)
            return node(side,p,row,cs)-F('0.00013')*abs(p[2])
        x,y=max(choices,key=merit)
    return x,y
def sub(p,q):return tuple(a-b for a,b in zip(p,q))
def endpoint(side,p,row,cs):
    z,m,w,y,t=row
    tl,th,zl,zh=(0,1-m,z,1-m) if side=='A' else (max(t,w+y),1,w,1-y)
    for _,_,v,(l,h),(a,b) in cs:
        tl,th,zl,zh=max(tl,a-4*v),min(th,b+4*v),max(zl,l-4*v),min(zh,h+4*v)
    assert tl<=th and zl<=zh
    c,a,b,h,l=p
    def vals(k,r,x,y):
        args=[x,y]
        if r and x<=-k/(2*r)<=y:args.append(-k/(2*r))
        return [s*(k+r*s) for s in args]
    v=max(abs(c+u+w) for u in vals(a,b,tl,th) for w in vals(h,l,zl,zh))
    return [up(v)]+der(side,p)[1:]
def segments(R,writer):
    rows,caps=read()
    seg={}
    for d in range(R,2*R):
        for side in 'AB':
            old=zero
            for left,right in zip(knots,knots[1:]):
                i,m=2*left,2*right
                pa,pb=knot(d,side,i),knot(d,side,m)
                writer.writerow([R,d,side,left,right,*pa,*pb])
                P,Q=coeff(side,*pa),coeff(side,*pb)
                slope=tuple(a/(right-left) for a in sub(Q,P))
                values,v,a,b=seg.setdefault((i,m),[[F(0)]*(m-i+1)]+[[F(0)]*13 for k in range(3)])
                for j in range(i,m+1):
                    # Evaluate endpoints separately. Each polynomial bounds the whole time axis.
                    g=lambda p:node(side,p,rows[d,j],caps.get((d,j,side),[]))
                    values[j-i]+=((m-j)*g(P)+(j-i)*g(Q))/((m-i)*R)
                dp,dq,ds,dj=[der(side,r) for r in (P,Q,slope,sub(slope,old))]
                dj=endpoint(side,sub(slope,old),rows[d,i],caps.get((d,i,side),[]))
                p0=endpoint(side,P,rows[d,i],caps.get((d,i,side),[]))
                q1=endpoint(side,Q,rows[d,m],caps.get((d,m,side),[]))
                d1=endpoint(side,slope,rows[d,m],caps.get((d,m,side),[]))
                for n in range(13):
                    v[n]+=(max(dp[n],dq[n])+(n*ds[n-1] if n else 0))/R
                    a[n]+=((p0[n] if i==0 else 0)+(n*dj[n-1] if n else 0))/R
                    if m==392:b[n]+=(q1[n]+(n*d1[n-1] if n else 0))/R
                old=slope
    return seg
def score(seg,x,R):
    u=x/R**2
    exp=[(F(a-8*j,GRID),F(a+8*j,GRID)) for j,(a,b) in enumerate(powers((u,F(0)),392))]
    def ends(j):return [u**(n+2)*abs(H*j-n/u)*exp[j][1] for n in range(12)]
    def conv(n,w,v):return sum(comb(n,j)*w[j]*v[n-j] for j in range(n+1))
    trap=edge=rem=F(0)
    for (i,m),(node,v,left,right) in seg.items():
        for j,g in enumerate(node,i):
            trap+=g*u*u*j*H*exp[j][g<0]*(H/2 if j in (i,m) else H)
        for j,h in [(i,left),(m,right)]:
            edge+=sum(H**n*b*conv(n-1,ends(j),h) for n,b in em)
        a,b=exp[i][1],exp[m][0]
        mass=(1+u*i*H)*a-(1+u*m*H)*b
        V=[u**n*(mass+n*(a-b)) for n in range(13)]
        rem+=H**12*em[-1][1]*conv(12,V,v)
    return trap-L,edge,rem
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    check_norm()
    with (HERE/'pieces.csv').open('w',newline='') as f,(HERE/'slopes.csv').open('w',newline='') as g:
        ww=csv.writer(f);ww.writerow('R d side from to a0 b0 a1 b1'.split())
        w=csv.writer(g);w.writerow('R x trap edge rem lower between'.split())
        for R in [11,10,9,8,7,6,5]:
            seg=segments(R,ww)
            prev_x=None
            for i in sorted(set(range(335,441,5))|set(range(350,357))):
                x=F(i,100);a,b,c=score(seg,x,R);v=a-b-c
                y='' if prev_x is None else decimal(min(v,prev)-L*4/prev_x**2*(x-prev_x)**2/8)
                out=[R,x,decimal(a),decimal(b,True),decimal(c,True),decimal(v),y]
                w.writerow(out);print(*out,flush=True)
                prev=v;prev_x=x
