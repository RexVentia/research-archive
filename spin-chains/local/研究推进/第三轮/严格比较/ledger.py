"""Independent radius, finite-chain and half-line budgets, with outward rounding."""
import csv
from functools import cache
from source import *
from transfer100 import transferred_radius
from rounding28 import check_gate

@cache
def split(n,p,s):
    # Bound the norm of the one-step generator defect, integrated per unit time.
    h=F(1,s)
    a,b=moments(F(p,4))
    cubic=old.sqrtb(b-a*a)[1]+old.sqrtb(F(9,8)*F(3415,1000)*F(p,4))[1]
    c4=bound(n,4)
    B=bulk(16)
    tail=F(253,100)*n*(4*h)**17/(18*(1-4*h))
    rate=cubic*h*h/24+h**3/16+c4*h**4/5+n*sum(B[k]*h**k/(k+1) for k in range(5,17))+tail
    return F(decimal(rate,True))


@cache
def startup(n,p):
    if n==114:
        with (HERE.parents[1]/'第28格/highrank_bridge.csv').open() as f:
            row=next(r for r in csv.DictReader(f) if F(r['t'])==135)
        return F(row['A_high_radius' if p==2 else 'B_high_radius'])
    assert n==151
    pad=F(sum(collar.forward(114,GRID,150,p)[1:100*GRID+1]),GRID*D)
    return transferred_radius(p)+pad+F('1e-11')


@cache
def trace(n,p,d,t):
    # For d <= right start the return bound at right with the universal initial norm.
    assert 0<=d<=29
    if n==151:
        return volume(max(180,t),p,29,151,(12,)*10)
    assert n==114
    right,spans=next((j,parts) for j,parts in [
        (12,(12,)+(11,)*8),(16,(12,)*8),
        (17,(12,)*7+(11,)),(21,(12,)*3+(11,)*5),
        (25,(12,)*6+(7,8)),(29,(12,)*6+(11,))] if j>=d)
    assert sum(spans)==112-right
    return volume(t,p,right,114,spans)


def local(row,p,d,e,v):
    if e>=F(7,10):return F(0)
    assert 0<e<F(7,10)
    # The arc argument is clipped to zero if it reaches pi/2.
    eps=F('1e-5')
    u=2*F(row[f'u{d}'])
    if p==2:
        a=abs(1-2*F(row[f'y{d}']))
        x=old.sqrtb(max(F(0),1-clip(a+eps)**2-clip(u+eps)**2))[0]
    else:x=clip(u-eps)
    lo=arc_interval(x,x,e)[0]
    return max(F(0),lo**2-4*v)


def table(n,p,stop):
    s,start,path=(10,135,HERE/f'short_{p}.csv') if n==114 else (12,100,HERE.parent/f'长链/extend_{p}.csv')
    rate=split(n,p,s)
    first=startup(n,p)
    check_gate(150,13,F('8.3e-11'),F('5e-10'))
    rows={}
    with path.open() as f:
        data=csv.DictReader(f)
        for row in data:
            t=F(row['t'])
            if t>stop:break
            if (2*t).denominator!=1:continue
            i=t-start
            assert i*2==len(rows)
            projection=F(row['range_error'])
            discard=F(row['discard_error'])
            assert projection>=i*s*2*(n-1)*F('3e-9')
            # Keep all gate and truncation charges and an extra global phase pad.
            e=first+rate*i+projection+discard+F('2e-6')
            if n==151:assert F(row['min_mass'])>F('.95') and F(row['max_mass'])<F('1.03')
            elif e>=F('.4'):raise ValueError('Need new norm check')
            rows[t]=row,e,[n,p,t,decimal(first,True),decimal(rate,True),decimal(projection,True),
                           decimal(discard,True),decimal(e,True)]
    assert stop in rows
    return rows


if __name__=='__main__':
    for n,s in ((92,32),(114,36),(114,10),(151,12)):
        for p in (1,2):
            print(n,p,s,float(split(n,p,s)),float(startup(n,p)) if n!=92 else '',flush=True)
