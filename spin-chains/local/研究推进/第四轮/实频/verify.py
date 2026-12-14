"""Rational real-frequency certificates. Run with assertions on, standard library only."""
import csv,sys
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial
from functools import cache
HERE=Path(__file__).resolve().parent
OLD=HERE.parents[1]/'第三轮'
sys.path.insert(0,str(OLD/'严格比较'))
from integrate import read,region,M,H,decimal,sqrt_up
G=10**130
assert H==F(1,2) and __debug__

@cache
def expseq(rate,n):
    x=rate*H
    assert 0<x<=1
    # alternating Taylor at degree 100 stays within one grid unit
    assert factorial(101)>G
    v=F(1)
    for j in range(100,0,-1):v=1-x*v/j
    u=int(v*G)
    assert 0<u<G
    out=[G]
    for i in range(n):out.append(out[-1]*u//G)
    return out # error at j <=3j/G by contraction

def nodes(extra):
    z=read(OLD/'严格比较/nodes.csv')
    if extra:
        with (OLD/'窄窗/extra.csv').open() as f:
            for r in csv.DictReader(f):
                j,i=int(r['d']),F(r['t'])/H
                assert i.denominator==1
                v=z.setdefault(j,[F(-1,4)]+[F(-1)]*392)
                v[int(i)]=max(v[int(i)],F(r['W_lower']))
    return z

def measures(y,r,a,h,n,start):
    N=len(y)-1
    assert y[0]==-F(1,4) and all(-1<=v<=1 for v in y)
    w=[int((v+1)*G)*(1 if i in (start,N) else 2) for i,v in enumerate(y)]
    assert all(F(b,G)<=(v+1)*(1 if i in (start,N) else 2) for i,(v,b) in enumerate(zip(y,w)))
    w[:start]=[0]*start
    rates=[F(a+j*h,r*r) for j in range(2*n+1)]
    seq=[expseq(x,N) for x in rates]
    sums=[H*F(sum(b*s for b,s in zip(w,z)),2*G*G) for z in seq]
    return rates,seq,sums

def direction(x,s,target):
    # A positive pivot gives a rational vector by completing squares.
    n=(len(x)+1)//2
    m=[s[i]-(1+target)/q for i,q in enumerate(x)]
    A=[[m[i+j] for j in range(n)] for i in range(n)]
    for i in range(n):
        if A[i][i]>0:
            v=[F(0)]*n
            v[i]=F(1)
            for j in reversed(range(i)):
                v[j]=-sum(A[j][k]*v[k] for k in range(j+1,i+1))/A[j][j]
            b=max(map(abs,v))
            assert sum(v[i]*v[j]*m[i+j] for i in range(n) for j in range(n))>0
            return [round(t/b*10**43) for t in v]
        assert A[i][i]<0
        for j in range(i+1,n):
            u=A[i][j]/A[i][i]
            for k in range(j,n):A[j][k]-=u*A[i][k]
    raise ValueError('no positive direction at this target')

def certify(r,a,h,n,target,extra,c=None,start=0):
    y=region(nodes(extra),r)
    N=len(y)-1
    x,z,s=measures(y,r,a,h,n,start)
    if c is None:c=direction(x,s,F(target))
    b=[sum(u*v for i,u in enumerate(c) for j,v in enumerate(c) if i+j==k) for k in range(2*n+1)]
    mass=sum(t/q for t,q in zip(b,x))
    assert mass>0
    b=[F(t,mass) for t in b]
    err=F(3*N,G)
    cond=sum(abs(t)/q for t,q in zip(b,x))
    low=sum(t*v for t,v in zip(b,s))-2*N*H*err*sum(map(abs,b))-1
    L=[F(1)]
    left=[];right=[]
    for j in range(9):
        d=[t*(-q)**j for t,q in zip(b,x)]
        left.append(abs(sum(t*F(p[start],G) for t,p in zip(d,z)))+err*sum(map(abs,d)))
        right.append(abs(sum(t*F(p[-1],G) for t,p in zip(d,z)))+err*sum(map(abs,d)))
        if j:
            # Cauchy with weight exp(-x0*t), keeping signed cross terms.
            sq=sum(u*v/(q+w-x[0]) for u,q in zip(d,x) for v,w in zip(d,x))
            T=F(100)
            alt=sum(u*v*(1/(q+w)+2/T/(q+w)**2+2/T**2/(q+w)**3)
                    for u,q in zip(d,x) for v,w in zip(d,x))
            if start:
                # Integrate the square from the first retained time; shift origin.
                cut=F(0)
                for u,q,p in zip(d,x,z):
                    for v,w,l in zip(d,x,z):
                        rate=q+w
                        coef=u*v*(1/rate+2/T/rate**2+2/T**2/rate**3)
                        cut+=coef*F(p[start]*l[start],G*G)+2*err*abs(coef)
                alt=min(alt,cut)
            L.append(sqrt_up(min(sq/x[0],T*alt)))
    Y=[F(2)]+M[1:];Y0=[F(3,4)]+[M[j] if j%2==0 else 0 for j in range(1,9)]
    if start:Y0=Y
    edge=F(0);opts=[]
    for m,den in [(2,12),(4,720),(6,30240),(8,1209600)]:
        fac=H**m/den
        edge+=fac*sum(comb(m-1,j)*(left[j]*Y0[m-1-j]+right[j]*Y[m-1-j]) for j in range(m))
        rem=fac*sum(comb(m,j)*L[j]*Y[m-j] for j in range(m+1))
        opts.append((edge+rem,m))
    cost,order=min(opts)
    return [r,a,h,len([v for v in b if v]),int(extra),start,order,decimal(low),decimal(cost,True),decimal(low-cost),decimal(cond,True),' '.join(map(str,c))]

def main():
    rows=[certify(r,F(9,2),1,1,0,False,[-91,100]) for r in range(5,12)]
    for r,a,h,n,goal in [(12,8,1,2,'.033'),(13,12,1,3,'.026'),(14,20,1,4,'.016'),(15,32,F(1,2),8,'.023'),(16,32,3,22,'.015')]:
        rows.append(certify(r,a,h,n,goal,r>=15,start=160 if r==16 else 0))
    assert all(F(v[9])>0 for v in rows[1:]) and len(rows)==12
    with (HERE/'bounds.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('R a h terms extra start_index order trap_lower cost_upper lower condition_upper polynomial_ascending'.split())
        for v in rows:
            print(v[:-1],flush=True)
            w.writerow(v)
if __name__=='__main__':main()
