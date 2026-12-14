"""Certify a continuous interval of slopes using the same entropy polynomials."""
from verify import *
from integrate import integrate,real_pair
def prepare():
    rows={}
    with (D/'components.csv').open() as f:
        for row in csv.DictReader(f):
            r=rows.setdefault(int(row['d']),[])
            assert F(row['t'])==len(r)*H
            r.append(tuple(F(row[k]) for k in 'AZ2 AM BZ2 BY BR2'.split()))
    W=[sum(rows[d][j][1]+rows[d][j][3]-1 for d in range(10,20))/10 for j in range(393)]
    print('W diagnostic',integrate(10,W,real_pair()),flush=True)
    segments={}
    seen=set()
    with (D/'bounds.csv').open() as f:
        for row in csv.DictReader(f):
            side=row['side'];d=int(row['d']);assert int(row['R'])==10
            assert (d,side) not in seen
            seen.add((d,side))
            cuts=[2*int(t) for t in row['cuts'].split()]
            params=row['params_per_mille'].split()
            assert cuts[0]==0 and cuts[-1]==392 and len(params)==len(cuts)-1
            old=zero
            for n,(i,m) in enumerate(zip(cuts,cuts[1:])):
                assert i<m
                P=coeff(side,*(F(int(k),1000) for k in params[n].split('/')))
                node,v,left,right=segments.setdefault((i,m),[[F(0)]*(m-i+1)]+[[F(0)]*9 for _ in range(3)])
                for j in range(i,m+1):node[j-i]+=lower(side,P,rows[d][j])/10
                for target,poly in [(v,P),(left,tuple(x-y for x,y in zip(P,old))),(right,P if m==392 else zero)]:
                    for j,b in enumerate(derivatives(side,poly)):target[j]+=b/10
                old=P
    assert seen=={(d,s) for d in range(10,20) for s in 'AB'}
    return segments
def certify(segments,x):
    u=x/100
    exp=[(F(a-8*j,GRID),F(a+8*j,GRID)) for j,(a,b) in enumerate(powers((u,F(0)),392))]
    def ends(j):return [u**(n+2)*abs(H*j-n/u)*exp[j][1] for n in range(8)]
    def conv(n,w,v):return sum(comb(n,j)*w[j]*v[n-j] for j in range(n+1))
    trap=edge=rem=F(0)
    for (i,m),(node,v,left,right) in segments.items():
        for j,g in enumerate(node,i):
            trap+=g*u*u*j*H*exp[j][g<0]*(H/2 if j in (i,m) else H)
        for j,h in [(i,left),(m,right)]:
            edge+=sum(H**n/b*conv(n-1,ends(j),h) for n,b in [(2,12),(4,720),(6,30240),(8,1209600)])
        a,b=exp[i][1],exp[m][0]
        mass=(1+u*i*H)*a-(1+u*m*H)*b
        V=[u**n*(mass+n*(a-b)) for n in range(9)]
        rem+=H**8/1209600*conv(8,V,v)
    return trap-L-edge-rem
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    check_norm()
    segments=prepare()
    with (D/'slopes.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('x lower_at_x lower_from_previous_to_x'.split())
        for i in range(245,506,5):
            x=F(i,100);b=certify(segments,x)
            val='' if i==245 else decimal(min(b,prev)-L*4/(x-F(1,20))**2*F(1,20)**2/8)
            w.writerow([x,decimal(b),val]);print(x,decimal(b),val,flush=True)
            prev=b
