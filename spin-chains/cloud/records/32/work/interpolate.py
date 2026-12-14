"""Certify half-line time integrals by high-order interpolation of z and det rho.
Independent of the entropy curvature calculation. All final endpoints are rational.
"""
from windows import *
from math import prod,factorial
from spectral import bound_exact
from decide import face
from bell_sites import arc_interval,clip
@cache
def nodes(p,t,d,inc):
    name,n,row,e=select(p,t,d,inc)
    z=1-2*F(row[f'y{d}']);c0,c1=mixed_coord(row,d,e);v=vol(n,d,t.__ceil__(),p)
    dz=F(2,10**6);a,b=arc_interval(clip(abs(z)-dz),clip(abs(z)+dz),e)
    zl,zh=(-b,-a) if z<0 else (a,b)
    # Folding at zero in arc_interval loses the signed continuation; restore
    # the opposite side by the trace-distance bound whenever zero is allowed.
    if a==0:zl=max(-b,z-dz-2*e);zh=min(b,z+dz+2*e)
    return ((max(F(-1),zl-2*v),min(F(1),zh+2*v)),(max(F(0),c0*c0/4-v),min(F(1,4),c1*c1/4+v)))
@cache
def coeff(x,h,k):
    seq=tuple(range(1-k//2,k//2+1));ww=[]
    for j in seq:ww.append(prod((x-i)/(j-i) for i in seq if i!=j))
    return seq,ww,abs(prod(x-i for i in seq))*h**k/factorial(k)
@cache
def moment(p,k):return bound_exact(F(p,4),k)
def weighted(t,h,d,p,x,k,inc):
    jj,ww,rest=coeff(x,h,k);bound=moment(p,k)
    # z on either copy has norm 1; P_singlet-I/2 has norm 1/2.
    boxes=[[-2*rest*bound,2*rest*bound],[-rest*bound,rest*bound]]
    for j,w in zip(jj,ww):
        v=nodes(p,t+j*h,d,inc)
        for obs in (0,1):
            lo,hi=v[obs]
            if w<0:lo,hi=hi,lo
            boxes[obs][0]+=w*lo;boxes[obs][1]+=w*hi
    return boxes
def best_entropy(p,t,h,d,x,inc):
    boxes=[[-1,1],[0,F(1,4)]]
    for k in (4,6,8):
        try:z=weighted(t,h,d,p,x,k,inc)
        except ValueError:continue
        for v,zz in zip(boxes,z):v[0]=max(v[0],zz[0]);v[1]=min(v[1],zz[1])
    (l,r),(s,u)=boxes;assert l<=r and s<=u
    a=F(max(0,l,-r));b=F(max(abs(l),abs(r)));c=sqrtb(4*s)[0];e=min(F(1),sqrtb(4*u)[1]);return face(b,e)[0],face(a,c)[1]
def verify_one(d,law,inc):
    a,b=center_window(d,law);t=a;total=F(0);h=F(1,2);subs=16
    while t<b:
        for i in range(subs):
            x=F(2*i+1,2*subs)
            y=best_entropy(2,t,h,d,x,inc)[1]-best_entropy(1,t,h,d,x,inc)[0]
            total+=h/subs*(y+F(186603,100000)*h/(4*subs))
        t+=h
    return [d,law,str(a),str(b),int((b-a)/h)*subs,cf.core.outward(total/(b-a),True)]
if __name__=='__main__':
    ids,tag=sys.argv[1:3]
    with (OUT/f'invariant_windows_{tag}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','power','left','right','subcells','halfline_average_upper'])
        for d in map(int,ids.split(',')):
            for law in ('3/2','2'):
                out=verify_one(d,law,False);w.writerow(out);f.flush();print(out,flush=True)
