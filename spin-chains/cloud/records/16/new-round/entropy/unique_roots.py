"""Proof by sign outside three neighborhoods and strict monotonicity inside."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import csv
from certify_fan import bernstein,lagrange,nodes,entropy_impurity
from refined_verify import intervals
from energy_moments import derivative_bound
from fast_entropy import log
from xxx_certificate import decimal_outward,sqrt_bounds
here=Path(__file__).resolve().parent
def read(n):
    with (here/f'root_nodes_{n}.csv').open() as f:return {F(r['time']):tuple(F(r[k]) for k in ('mixed_lo','mixed_hi','axial2_lo','axial2_hi')) for r in csv.DictReader(f)}
def lin_bounds(inp,B):
    vals=[]
    for k in range(4):
        a=sum(min(w*B[i][k] for w in inp[i]) for i in range(4))
        b=sum(max(w*B[i][k] for w in inp[i]) for i in range(4))
        vals.append((a,b))
    return min(a for a,b in vals),max(b for a,b in vals)
@lru_cache(None)
def coeff(x,h):
    L=[];D=[];rem=F(0)
    for i,xi in enumerate(nodes):
        lg=lagrange(i)
        L.append(bernstein(lg,x,h))
        dv=bernstein([lg[1],2*lg[2],3*lg[3],F(0)],x,h)
        D.append(dv)
        rem+=max(abs(z) for z in dv)*max(abs(x-xi),abs(x+h-xi))**4
    return L,D,rem*F(1,8*24)
@lru_cache(None)
def peano(x,h):
    # Peano kernel for derivative minus derivative of the cubic interpolant.
    # On each x-u rectangle it is tensor-polynomial, except at u=x.
    # Its first truncated-square term is separately bounded on the diagonal.
    _,D,_=coeff(x,h)
    X=bernstein([F(0),F(1),F(0),F(0)],x,h)
    X2=bernstein([F(0),F(0),F(1),F(0)],x,h)
    total=F(0);step=F(1,32)
    for j in range(4,28):
        u=F(j,32);v=u+step
        U=bernstein([F(0),F(1),F(0),F(0)],u,step);U2=bernstein([F(0),F(0),F(1),F(0)],u,step)
        terms=[[(xi-u)**(3-l)*(xi-v)**l/6 if v<=xi else F(0) for l in range(4)] for xi in nodes]
        extreme=F(0)
        for k in range(4):
            for l in range(4):
                value=-sum(D[i][k]*terms[i][l] for i in range(4))
                if v<=x:
                    value+=(X2[k]-2*X[k]*U[l]+U2[l])/2
                    peak=abs(value)
                elif u>=x+h: peak=abs(value)
                else: peak=max(abs(value),abs(value+(x+h-u)**2/2))
                extreme=max(extreme,peak)
        total+=extreme*step
    return total/8
def deriv_input(inp,D,err):
    a,b=lin_bounds(inp,D)
    return 2*a-err,2*b+err
def product(a,b):return min(x*y for x in a for y in b),max(x*y for x in a for y in b)
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def negate(a):return -a[1],-a[0]
def der_ent(v):
    a,b=v
    assert a>0
    rl,_=sqrt_bounds(1-b);_,rh=sqrt_bounds(1-a)
    def ev(r):
        if r==0:return F(1,2),F(1,2)
        qlo,qhi=log((1-r)/(1+r))
        return -qhi/(4*r),-qlo/(4*r)
    return ev(rl)[0],ev(rh)[1]
REGIONS=((F(31,2),F(255,16),-1),(F(133,8),F(137,8),1),(F(145,8),F(149,8),-1))
def run():
    tabs=read(2),read(4);energies=[derivative_bound(p) for p in (F(1,2),F(1,4))]
    allrows=[];failed=[]
    for k in range(96,161):
        mid=F(k,8);ts=[mid+F(j,16) for j in (-3,-1,1,3)]
        rows=[[tab[t] for t in ts] for tab in tabs]
        def cover(i,level):
            t=mid-F(1,16)+F(i,8*level);b=t+F(1,8*level)
            if t<12 or b>20:return
            target=[s for a,end,s in REGIONS if a<=t and b<=end]
            assert all(not(t<a<b or t<end<b) for a,end,_ in REGIONS)
            expected=target[0] if target else (1 if sum(end<=t for a,end,s in REGIONS)%2==0 else -1)
            xx,hh=F(3,8)+F(i,4*level),F(1,4*level)
            L,D,delta=coeff(xx,hh)
            if target:delta=min(delta,peano(xx,hh))
            results=[]
            for obs,e in zip(rows,energies):
                inputs=[r[:2] for r in obs],[r[2:] for r in obs]
                m,z=[intervals(w,L,e*q*F(9,4096*16*24)) for w,q in zip(inputs,(4,2))]
                if not target:
                    results.append(sub(entropy_impurity((1-z[1],1-z[0])),entropy_impurity(m)))
                else:
                    md,zd=[deriv_input(w,D,e*q*delta) for w,q in zip(inputs,(4,2))]
                    results.append(sub(product(der_ent((1-z[1],1-z[0])),negate(zd)),product(der_ent(m),md)))
            lo,hi=sub(results[0],results[1])
            ok=lo>0 if expected==1 else hi<0
            if not ok and level<32:
                cover(i*2,2*level);cover(i*2+1,2*level)
                return
            if not ok:failed.append((t,b,bool(target),expected,float(lo),float(hi)))
            allrows.append((t,b,'derivative' if target else 'gap',expected,decimal_outward(lo),decimal_outward(hi,True)))
        for i in range(4):cover(i,4)
    if failed:
        print('inconclusive',len(failed),failed[:6]);print('last failed',failed[-3:])
    with (here/'root_cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('from_theta','to_theta','quantity','wanted_sign','lower','upper'));w.writerows(allrows)
    assert not failed
    assert allrows[0][0]==12 and allrows[-1][1]==20 and all(x[1]==y[0] for x,y in zip(allrows,allrows[1:]))
    for a,b,s in REGIONS:
        seg=[row for row in allrows if a<=row[0] and row[1]<=b]
        lo,hi=min(F(x[4]) for x in seg),max(F(x[5]) for x in seg)
        print(a,b,'derivative',decimal_outward(lo),decimal_outward(hi,True))
    print('Exactly three simple zeros on [12,20].')
if __name__=='__main__':run()
