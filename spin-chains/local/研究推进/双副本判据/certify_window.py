"""Rational replay of a two-site, four-time half-line certificate."""
import csv
import io
import json
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ZIP = HERE.parents[1] / "资料库原件" / "XXX_Sign_Front_Evidence.zip"
S, H = F(11,12), F(1,8)
TIMES = [F(j,16) for j in (253,255,257,259)]
Q = 10**18

def floor18(x):
    return F((x*Q).__floor__(),Q)

def ceil18(x):
    return -floor18(-x)

def log_small(x):
    # 1 <= x <= 2. Positive atanh series with geometric tail.
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    y = 2*sum(z**(2*k+1)/(2*k+1) for k in range(36))
    return floor18(y),ceil18(y+2*z**73/(73*(1-z*z)))

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def scale(x,a):
    ends = (x*a[0],x*a[1])
    return min(ends),max(ends)

def mul(a,b):
    ends = [x*y for x in a for y in b]
    return min(ends),max(ends)

LN2=log_small(F(2))

def log_large(x):
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2)**k:
        k -= 1
    return add(log_small(x/F(2)**k),scale(k,LN2))

K=scale(F(3,11),log_large(F(23)))
ENT=add(log_large(F(24)),scale(F(-23,24),log_large(F(23))))
CONST=add(ENT,scale(S*S,K))

def moments(p):
    # For Omega_p times a function, the Hamiltonian acts by exchange
    # differences and boundary occupation. Degree j uses the first j sites.
    labels=range(16)
    v=[[F(1) for x in labels]]
    for _ in range(4):
        old=v[-1]
        v.append([(F(x&1)-p)*old[x]+sum((old[x]-old[x^(3<<j)])/2 for j in range(3)
                    if ((x>>j)^(x>>(j+1)))&1) for x in labels])
    prob=[p**x.bit_count()*(1-p)**(4-x.bit_count()) for x in labels]
    mu=[sum(prob[x]*v[j//2][x]*v[j-j//2][x] for x in labels) for j in range(9)]
    nu=[sum(comb(j,k)*mu[k]*mu[j-k] for k in range(j+1)) for j in range(9)]
    def sqrt_up(x):
        z=isqrt((x*Q*Q).__floor__())
        return F(z,Q) if F(z*z,Q*Q)==x else F(z+1,Q)
    m4=2*sum(comb(4,k)*sqrt_up(nu[2*k]*nu[8-2*k]) for k in range(5))
    return mu,nu,m4

def envelope(nodes,m4):
    # Lagrange nodes -1,0,1,2 have signs -,+,+,- on [0,1].
    abscissas=[-1,0,1,2]
    values=[nodes[i][0 if i in (0,3) else 1] for i in range(4)]
    coeff=[F(0)]*4
    for j,x in enumerate(abscissas):
        other=[v for v in abscissas if v!=x]
        poly=[F(1)]
        for v in other:
            poly=[y-v*z for y,z in zip([0]+poly,poly+[0])]
        factor=values[j]/prod(x-v for v in other)
        coeff=[a+factor*b for a,b in zip(coeff,poly)]
    bern=[sum(coeff[i]*F(comb(k,i),comb(3,i)) for i in range(k+1)) for k in range(4)]
    err=m4*F(9,16)*H**4/factorial(4)
    return [ceil18(b) for b in bern],ceil18(err),ceil18(max(bern)+err)

def solve():
    with ZipFile(ZIP) as z:
        tables=[]
        for n in (2,4):
            raw=z.read(f"new-round/entropy/outer_{n}.csv").decode()
            tables.append({(F(r['time']),int(r['d'])):r for r in csv.DictReader(io.StringIO(raw))})
    unodes,wnodes,details=[],[],[]
    for t in TIMES:
        def avg(table,key):
            return sum(F(table[t,d][key]) for d in (6,7))/2
        a,b=tables
        x=avg(a,'mixed_lo'),avg(a,'mixed_hi')
        y=1-avg(b,'mixed_hi')-avg(b,'axial2_hi'),1-avg(b,'mixed_lo')-avg(b,'axial2_lo')
        u=add(add(CONST,scale(-1,mul(K,y))),scale(-1,mul(LN2,x)))
        w=scale(F(1,4),add(add(x,y),(-1,-1)))
        unodes.append(u);wnodes.append(w)
        details.append(dict(t=str(t),X=x,Y=y,U=(floor18(u[0]),ceil18(u[1])),w=w))
    ma,na,a4=moments(F(1,2));mb,nb,b4=moments(F(1,4))
    ub=envelope(unodes,LN2[1]*a4+K[1]*b4)
    wb=envelope(wnodes,(a4+b4)/4)
    assert ub[2]<0 and wb[2]<F(27,1000)
    result=dict(input=ZIP.name,sites=[6,7],nodes=details,mu_A=ma,mu_B=mb,nu_A=na,nu_B=nb,
                M4_X=a4,M4_Y=b4,columns=["Bernstein upper coefficients","remainder upper","window upper"],
                U=ub,w=wb,certified_time=["255/16","257/16"])
    print('U upper',float(ub[2]),'w upper',float(wb[2]),'M4',float(a4),float(b4))
    print('U nodes',[float(x[1]) for x in unodes])
    (HERE/'certified_window.json').write_text(json.dumps(result,default=str,indent=2)+'\n',encoding='utf8')

if __name__=='__main__':
    solve()
