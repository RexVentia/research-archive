"""Extend previous strictly-positive prefix at d=26 using both-endpoint lower enclosures."""
from windows import *

def upper_curve(t,u,d):
    h=u-t;rc={}
    for p in (2,1):
        bound=[]
        for x in (t,u):
            _,n,row,e=select(p,x,d,False);s=sqrtb(F(p,4)*(1-F(p,4)))[1]
            c=mixed_coord(row,d,e+h*s/2)[0]
            bound.append(min(F(1),sqrtb(1-c*c)[1]+2*vol(n,d,u.__ceil__(),p)))
        rc[p]=max(bound)
    a,b=rc[2],rc[1];assert 0<a<1 and 0<b<1
    return mass(2)*atanh_up(a)+mass(1)*atanh_up(b)+atanh_up(a)/a

def lower_g(t,d):return single(2,t,d,300,False)[0]-single(1,t,d,300,False)[1]
if __name__=='__main__':
    d=26;t=F(88);prior_end=F(5449,64)
    old=list(csv.DictReader((PRIOR/'new25-run'/'prefix26_final.csv').open()))
    assert F(old[0]['left'])<=prior_end and F(old[-1]['right'])==t and all(F(r['G_lower'])>0 for r in old)
    assert all(F(o['right'])==F(n['left']) for o,n in zip(old,old[1:]))
    with (OUT/'prefix26.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['left','right','node_lo','node2_lo','K_hi','minimum_lower']);v0=lower_g(t,d)
        while t<F(94):
            u=t+F(1,10);v1=lower_g(u,d);h=u-t;K=upper_curve(t,u,d)
            vertex=max(F(0),min(h,h/2-(v1-v0)/(h*K)))
            def bound(x):
                y=min(vertex,x);return v0+(v1-v0)*y/h-K*y*(h-y)/2
            if bound(h)<=0:
                a,b=0,2**16
                while b-a>1:
                    m=(a+b)//2
                    if bound(h*m/2**16)>0:a=m
                    else:b=m
                u=t+h*a/2**16
            ans=[t,u,cf.core.outward(v0,False,10**12),cf.core.outward(v1,False,10**12),cf.core.outward(K,True,10**12),cf.core.outward(bound(u-t),False,10**12)];w.writerow(ans);f.flush()
            if u!=t+h:break
            t=u;v0=v1
        q=F(33,4000);tail_lower=v0-q*F(186603,10**5)
        assert t==94 and tail_lower>0
        print('positive prefix',ans,'Lipschitz extension',str(t+q),'lower at end',cf.core.outward(tail_lower,False,10**12),flush=True)
