"""Certify true entropy averages with the same Gamma(8, rate 8) used for J."""
from verify import *
from math import factorial
def gamma(rate):
    u=rate
    ex=[(F(x-8*i,GRID),F(x+8*i,GRID)) for i,(x,y) in enumerate(powers((u,F(0)),392))]
    def p(i,k):return (u*i*H)**k/factorial(k)
    def tail(i,k,side):return ex[i][side]*sum(p(i,j) for j in range(k+1))
    # d^n k(t) is u^n times a signed sum of probability densities
    # with shape 8-l, coefficient (-1)^(n-l) binomial(n,l).
    K=[tuple(u*p(i,7)*x for x in pair) for i,pair in enumerate(ex)]
    @cache
    def ends(i):
        return [up(u**(n+1)*ex[i][1]*abs(sum((-1)**(n-l)*comb(n,l)*p(i,7-l)
                       for l in range(min(7,n)+1)))) for n in range(8)]
    @cache
    def mass(i,m):
        return [up(u**n*sum(comb(n,l)*(tail(i,7-l,1)-tail(m,7-l,0))
                         for l in range(min(7,n)+1))) for n in range(9)]
    return K,ends,mass
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    check_norm()
    rows={}
    with (D/'components.csv').open() as f:
        for row in csv.DictReader(f):
            r=rows.setdefault(int(row['d']),[])
            assert F(row['t'])==len(r)*H
            r.append(tuple(F(row[k]) for k in 'AZ2 AM BZ2 BY BR2'.split()))
    cuts={'A':[0,40,65,95,120,145,170,196],'B':[0,30,55,95,125,143,164,196]}
    with (D/'gamma8.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('R d side trap_lower edge_upper rem_upper cuts params'.split())
        for r in [11,10,9]:
            ker=gamma(F(8,r*r))
            total=[F(0)]*3
            for d in range(r,2*r):
                assert len(rows[d])==393
                for side in 'AB':
                    a,b,c,params=bound(side,rows[d],ker,cuts[side])
                    w.writerow([r,d,side,decimal(a),decimal(b,True),decimal(c,True),' '.join(map(str,cuts[side])),params])
                    for j,v in enumerate([a,b,c]):total[j]+=v/r
            a,b,c=total
            print(r,decimal(a-L),decimal(b,True),decimal(c,True),decimal(a-L-b-c),flush=True)
