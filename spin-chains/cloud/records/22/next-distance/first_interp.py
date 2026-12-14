from fractions import Fraction as F
from functools import lru_cache
from math import factorial,prod
from first_window import load,c,phi,sqrtb,sqceil,window
from derivative import derivative

def mul(a,b):
    vals=[x*y for x in a for y in b];return min(vals),max(vals)
@lru_cache(maxsize=None)
def lag(m,part,total):
    x=(F(part,total),F(part+1,total));nodes=list(range(1-m//2,1+m//2))
    pp=(F(1),F(1));coefs=[]
    for j in nodes:pp=mul(pp,(x[0]-j,x[1]-j))
    for j in nodes:
        a=(F(1),F(1));den=1
        for k in nodes:
            if j!=k:
                a=mul(a,(x[0]-k,x[1]-k));den*=j-k
        coefs.append(tuple(sorted(v/den for v in a)))
    return coefs,max(map(abs,pp))/(2**m*factorial(m))
@lru_cache(maxsize=None)
def points(nm,t,d):
    n,s,records=load(nm);p=F(1,2) if nm.startswith('A') else F(1,4)
    if t==0:return ((p,p),(F(0),F(0)))
    r=records[t];y=F(r[f'y{d}']);u=F(r[f'u{d}']);e=c.radius(r,n,s);z=F(1,10**6)
    a=abs(1-2*y);b=2*u
    lo=sqrtb(max(F(0),1-(a+2*z)**2-(b+2*z)**2))[0]/2
    hi=sqrtb(max(F(0),1-max(F(0),a-2*z)**2-max(F(0),b-2*z)**2))[1]/2
    return ((max(F(0),y-z-e),min(F(1),y+z+e)),(max(F(0),lo-e)**2,min(F(1,2),hi+e)**2))
def interpolate(nm,j,d,coefs,err,m):
    p=F(1,2) if nm.startswith('A') else F(1,4)
    tab=[points(nm,F(j+k,2),d) for k in range(1-m//2,1+m//2)]
    res=[]
    for obs,limit in [(0,F(1)),(1,F(1,4))]:
        ref=sum(tab[m//2-1][obs])/2;acc=[ref,ref]
        for pair,vals in zip(coefs,tab):
            cc=mul(pair,tuple(x-ref for x in vals[obs]))
            acc[0]+=cc[0];acc[1]+=cc[1]
        dt=err*derivative(p,m,1+obs)
        res.append((max(F(0),acc[0]-dt),min(limit,acc[1]+dt)))
    return res
def gap(a,b):
    y,d=a;y2,d2=b
    eyA=phi(max(abs(1-2*y[0]),abs(1-2*y[1])))[0]
    eyB=phi(max(F(0),1-2*y2[1],2*y2[0]-1))[1]
    lamA=sqrtb(1-4*d[1])[0];lamB=min(F(1),sqrtb(1-4*d2[0])[1])
    return eyA-phi(lamA)[1]-eyB+phi(lamB)[0]
def cell(d,j,m=10,bins=64):
    # For the early origin use the independent two-replica amplitude bridge.
    other=window(d,F(j,2),F(j+1,2))
    if j<m//2-1 or other>0:return other
    vals=[]
    for k in range(bins):
        co,err=lag(m,k,bins)
        a=interpolate('Anew',j,d,co,err,m);b=interpolate('Bnew',j,d,co,err,m)
        vals.append(gap(a,b))
    return max(other,min(vals))
if __name__=='__main__':
    import sys
    d=int(sys.argv[1]);stop=int(sys.argv[2]);vs=[]
    for j in range(2*stop):
        b=cell(d,j)
        if b<=0:
            print('first undecided',[j/2,(j+1)/2],float(b));break
        vs.append(b)
    print('d',d,'strict through',len(vs)/2,'lower',c.outlo(min(vs)))
