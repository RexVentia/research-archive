"""Exact outward checks, using round-5 rational arithmetic. Run from any directory."""
import sys
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'第五轮'/'分支演化'))
from check_constants import I,F,root,log,at

c=I('.34')
y=root(1-c*c)
a=c*at(y)/y
e=log(2)-y*at(y)-log(1-y*y)*F(1,2)
k=a*c-e
b=2*a-1
curv=(at(y)-y)/(y*y*y)
assert b.l>0 and b.h<c.l and (curv*c*c-b*b*F(3,2)).l>0
v=[I(s) for s in ('.88','-.34','.23')]
r=root(sum(x*x for x in v));z=v[2]
g=[x*at(r)/r for x in v];g[2]-=at(z)
cost=log(2)+k-log((1-r*r)/(1-z*z))*F(1,2)
rounded=list(map(F,['.629698','1.912225','-.738814','.265597']))
err=sum(max(abs(t.l-u),abs(t.h-u)) for t,u in zip([a,*g],rounded))
K=F('2.177545')
assert cost.h+err<K
N=root(sum(u*u for u in rounded[1:]))
gain=rounded[0]*F('.30')+N*F('.963')-K
assert gain.l>F('.001') and (N+K+rounded[0]).h<F('4.875')
print('curvature slack >',float((curv*c*c-b*b*F(3,2)).l))
print('cost including rounding <=',float(cost.h+err))
print('norm approx',float(N.l),'threshold gain >=',float(gain.l))
