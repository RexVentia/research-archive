"""Half-line sign enclosure for the new backward bridge and the existing forward runs."""
import csv, os, sys
from functools import cache
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
study=Path(os.environ.get('XXX_STUDY',root/'original/research/latest_evidence/study'))
os.environ.setdefault('XXX_BASE',str(root/'large'))
sys.path.insert(0,str(study))
from retime import cf,choose,decimal,down,up,sources
from windows import mixed_coord,sqrtb,vol,mass,atanh_up,PRIOR
sys.path.insert(0,str(PRIOR/'next-certs/next-time'))
from first_wait import dd,node
D=28
L=F(186603,100000)
@cache
def backwards(p):
    rk={2:72,1:60}[p]
    with (here/f'back_{p}_114_24_{rk}.csv').open() as f:return {F(r['t']):r for r in csv.DictReader(f)}
@cache
def best(p,t):
    opts=[]
    if t in backwards(p):
        row=backwards(p)[t];e,starter,_,_=choose(p,F(100),D)
        assert starter=='mid'
        e+=F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+cf.sharp(114,24,100-t,F(p,4))
        opts.append((e,row,'back'))
    try:
        e,n,r,_=choose(p,t,D);opts.append((e,r,n))
    except ValueError:pass
    return min(opts,key=lambda x:x[0])
@cache
def nodeinfo(p,t):
    e,row,source=best(p,t);v=vol(114,D,t.__ceil__(),p)
    cf.core.fine.radius=lambda *_:e
    l,h=cf.core.fine.asym(row,114,1,D,pieces=210)
    pad=cf.entropy_padding(row,p,D,e,v)
    det=node(row,D,e)[1][0]-v
    return down(l-pad),up(h+pad),down(det),source
def upper_curv(q,t,u):
    h=u-t
    d=min(nodeinfo(q,t)[2],nodeinfo(q,u)[2])-dd(2,F(q,4),'D')*h*h/8
    if d<=0:return F(1)
    return min(F(1),sqrtb(max(F(0),1-4*d))[1])
def curve(t,u):
    a,b=(upper_curv(q,t,u) for q in (2,1))
    if a>=1 or b>=1:return None
    return up(mass(2)*atanh_up(a)+mass(1)*atanh_up(b)+atanh_up(a)/a)
def g(t):return nodeinfo(2,t)[0]-nodeinfo(1,t)[1]
def minimum(t,u,g0,g1,x,K):
    h=u-t
    # Pointwise cones from both endpoint lower enclosures. Minimize their maximum.
    b=max(F(0),min(x,(g0-g1+L*h)/(2*L)))
    v=max(g0-L*b,g1-L*(h-b))
    if K:
        b=max(F(0),min(x,h/2-(g1-g0)/(h*K)))
        v=max(v,g0+(g1-g0)*b/h-K*b*(h-b)/2)
    return down(v)
def main():
    sets=[set(backwards(p))|set.union(*(set(t for t,r in rs.items() if f'u{D}' in r) for _,n,rs,_ in sources(p,True) if n==114)) for p in (2,1)]
    ts=sorted(t for t in sets[0]&sets[1] if 98<=t<=120)
    assert ts[0]==98
    with (here/'prefix_extended.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['left','right','next_node','G0_lower','G1_lower','K_upper','G_lower'])
        least=F(1)
        for t,u in zip(ts,ts[1:]):
            h=u-t;g0=g(t);g1=g(u);K=curve(t,u);x=h
            if minimum(t,u,g0,g1,h,K)<=F(1,10**7):
                lo,hi=0,10000
                while hi-lo>1:
                    m=(lo+hi)//2
                    if minimum(t,u,g0,g1,h*m/10000,K)>F(1,10**7):lo=m
                    else:hi=m
                x=h*lo/10000
            if x:
                val=minimum(t,u,g0,g1,x,K);least=min(least,val)
                w.writerow([str(t),str(t+x),str(u),decimal(g0),decimal(g1),decimal(K) if K else '',decimal(val)]);f.flush()
            if x<h:
                print('covered until',t+x,'first failed interval',t,u,'min',decimal(least),flush=True);break
            if u.denominator==1: print(u,decimal(g1),flush=True)
if __name__=='__main__':main()
