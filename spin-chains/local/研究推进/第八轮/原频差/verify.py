"""Rational certificate for the entropy difference at the original frequency pair.
Run assemble.py first if components.csv has not been generated.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from functools import cache
import csv,sys
import numpy as np
D=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(D.parents[1]/'第三轮/严格比较'))
from integrate import powers,GRID,H
from gamma_bound import A,B,sqrt_up,decimal
L=F(693147181,10**9)
assert 2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(20))+F(3,3**41)<L
N=320
series=[F(1,2*i*(2*i-1)) for i in range(1,N+1)]
packed=L-sum(series)
assert packed>0
def rd(x):return F((x*10**13).__floor__(),10**13)
def up(x):return -rd(-x)
@cache
def fit(s):
    f=a=F(0)
    for c in reversed(series):
        a=a*s+f+c
        f=(f+c)*s
    tangent=(rd(f-a*s),rd(a))
    f+=packed*s**(N+1)
    a+=packed*(N+1)*s**N
    b=(L-f-a*(1-s))/(1-s)**2
    return tangent,tuple(map(up,(f-a*s+b*s*s,a-2*b*s,b)))
def moments4(p):
    v=[[F(1)]*256]
    for _ in range(8):
        u=v[-1]
        v.append([((x&1)-p)*u[x]+sum((u[x]-u[x^(3<<j)])/2 for j in range(7)
                                   if ((x>>j)^(x>>(j+1)))&1) for x in range(256)])
    q=[p**x.bit_count()*(1-p)**(8-x.bit_count()) for x in range(256)]
    mu=[sum(q[x]*v[n//2][x]*v[n-n//2][x] for x in range(256)) for n in range(17)]
    for _ in range(2):mu=[sum(comb(n,j)*mu[j]*mu[n-j] for j in range(n+1)) for n in range(17)]
    return [up(sum(comb(n,j)*sqrt_up(mu[2*j]*mu[2*n-2*j]) for j in range(n+1))) for n in range(9)]
def check_norm():
    # Symmetrized product of Pauli dot products. Verify both bounds by exact LDL.
    def sw(x,i,j):
        return x^((((x>>i)^(x>>j))&1)*((1<<i)+(1<<j)))
    M=[[0]*16 for _ in range(16)]
    for x in range(16):
        for j,k,l in [(1,2,3),(2,1,3),(3,1,2)]:
            y=sw(x,0,j);z=sw(x,k,l)
            for i,h in [(x,1),(y,-2),(z,-2),(sw(y,k,l),4)]:M[x][i]+=h
    for a,b in [(1,5),(-1,15)]:
        V=[[F(a*M[i][j]+b*(i==j)) for j in range(16)] for i in range(16)]
        for i in range(16):
            assert V[i][i]>=0
            if V[i][i]==0:
                assert not any(V[i][i:])
            else:
                for j in range(i+1,16):
                    for k in range(i+1,16):V[j][k]-=V[j][i]*V[i][k]/V[i][i]
@cache
def moments(side):
    two=list(map(up,A if side=='A' else B))
    four=moments4(F(1,2) if side=='A' else F(1,4))
    return two,four
# P = c + a*T + b*T^2 + h*Z + l*Z^2, T=|r|^2, Z=r_z^2
zero=(F(0),)*5
@cache
def derivatives(side,P):
    c,a,b,h,l=P
    two,four=moments(side)
    result=[abs(c)+abs(a)+abs(b)+abs(h)+abs(l),
            max(abs(a),abs(a+2*b))+max(abs(h),abs(h+2*l))]
    for n in range(2,9):
        result.append(up((abs(a)+abs(h)/2)*two[n]+(abs(b)*F(10,3)+abs(l))*four[n]))
    return result
def kernel(r):
    a,b=F(23,10*r*r),F(27,10*r*r)
    C=1/(1/a-1/b)
    def path(x):
        return [(F(y-8*j,GRID),F(y+8*j,GRID)) for j,(y,_) in enumerate(powers((x,F(0)),392))]
    X,Y=path(a),path(b)
    K=[(max(F(0),rd(C*(x[0]-y[1]))),up(C*(x[1]-y[0]))) for x,y in zip(X,Y)]
    @cache
    def endpoints(i):
        return [up(C*max(abs(u*(-a)**j-v*(-b)**j) for u in X[i] for v in Y[i])) for j in range(8)]
    @cache
    def mass(i,m):
        u=(X[i][1]-X[m][0])/a;v=(Y[i][1]-Y[m][0])/b
        return [up(C*(u-(Y[i][0]-Y[m][1])/b))]+[up(C*(u*a**j+v*b**j)) for j in range(1,9)]
    return K,endpoints,mass
def lower(side,P,row):
    z,m,w,y,t=row
    c,a,b,h,l=P
    if side=='A':
        assert b<=0 and h>=0 and not l
        return c+h*z+min(0,(1-m)*(a+b*(1-m)))
    assert not b and l<=0 and h<=0
    q=max(t,w+y)
    assert q<=1
    return min(c+a*s+(s-y)*(h+l*(s-y)) for s in (q,F(1)))
@cache
def coeff(side,x,y):
    if x==0:return zero
    if side=='A':
        c,a,b=fit(x)[1]
        return (L-c,-a,-b,F(1,2),F(0))
    c,a=fit(x)[0]
    h,j,l=fit(y)[1]
    return (c-h,a,F(0),-j,-l)
def choose(side,rows,weights):
    # Only chooses rational trial parameters. All subsequent bounds are exact.
    z,m,w,y,t=np.array(rows,float).T
    k=np.array(weights,float)
    q=np.maximum(t,w+y)
    scores=[(0,F(0),F(0))]
    for i in [*range(10,991,10),995,999]:
        x=F(i,1000)
        for s in ([0] if side=='A' else [10,80,150,230,320]):
            u=F(s,1000)
            c,a,b,h,l=map(float,coeff(side,x,u))
            if side=='A':g=c+h*z+np.minimum(0,(1-m)*(a+b*(1-m)))
            else:g=np.minimum(c+a*q+(q-y)*(h+l*(q-y)),c+a+(1-y)*(h+l*(1-y)))
            scores.append((float(k@g),x,u))
    return max(scores)[1:]
def bound(side,rows,ker,cuts):
    K,ends,mass=ker
    old=zero;trap=edge=rem=F(0);parameters=[]
    def convolution(n,v,w):return sum(comb(n,j)*v[j]*w[n-j] for j in range(n+1))
    def correction(i,P,Q):
        v=derivatives(side,tuple(x-y for x,y in zip(P,Q)))
        return sum(H**n/b*convolution(n-1,ends(i),v) for n,b in [(2,12),(4,720),(6,30240),(8,1209600)])
    for t,u in zip(cuts,cuts[1:]):
        i,m=2*t,2*u
        weights=[K[j][0]*(H/2 if j in (i,m) else H) for j in range(i,m+1)]
        params=choose(side,rows[i:m+1],weights)
        P=coeff(side,*params)
        parameters.append('/'.join(str(int(x*1000)) for x in params))
        for j,w in enumerate(weights,i):
            g=lower(side,P,rows[j])
            # Signed node value requires an upper enclosure on k when negative.
            trap+=g*(w if g>=0 else K[j][1]*(H/2 if j in (i,m) else H))
        edge+=correction(i,old,P)
        rem+=H**8/1209600*convolution(8,mass(i,m),derivatives(side,P))
        old=P
    edge+=correction(m,old,zero)
    return trap,edge,rem,' '.join(parameters)
def main():
    if not __debug__:raise RuntimeError('Assertions required')
    check_norm()
    rows={}
    with (D/'components.csv').open() as f:
        for row in csv.DictReader(f):
            r=rows.setdefault(int(row['d']),[])
            assert F(row['t'])==len(r)*H
            r.append(tuple(F(row[k]) for k in 'AZ2 AM BZ2 BY BR2'.split()))
            assert all(0<=v<=1 for v in r[-1])
    cuts={'A':[0,30,65,145,196],'B':[0,25,55,143,164,196]}
    with (D/'bounds.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('R d side trap_lower edge_upper rem_upper cuts params_per_mille'.split())
        for r in [10]:
            ker=kernel(r)
            total=[F(0)]*3
            for d in range(r,2*r):
                assert len(rows[d])==393
                for side in 'AB':
                    a,b,c,params=bound(side,rows[d],ker,cuts[side])
                    w.writerow([r,d,side,decimal(a),decimal(b,True),decimal(c,True),' '.join(map(str,cuts[side])),params])
                    for j,v in enumerate([a,b,c]):total[j]+=v/r
            a,b,c=total
            print(r,decimal(a-L),decimal(b,True),decimal(c,True),decimal(a-L-b-c),flush=True)
if __name__=='__main__':main()
