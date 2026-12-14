"""Independent 70-digit recomputation of every quadrature sum and remainder budget."""
import mpmath as mp
from integrate import HERE,read,region,tests,H,M,csv,F,comb

mp.mp.dps=70
def real(x):
    return mp.mpf(x.numerator)/x.denominator if isinstance(x,F) else mp.mpf(x)

def check(row,data):
    R=int(row['R'])
    terms=dict(tests())[row['test']]
    z=[mp.mpc(real(x),real(y)) for (x,y),_ in terms]
    c=[mp.mpc(real(x),real(y)) for _,(x,y) in terms]
    norm=mp.re(sum(a/b for a,b in zip(c,z)))
    c=[a/(norm*R**2) for a in c]
    z=[b/R**2 for b in z]
    nodes=region(data,R)
    h=real(H)
    T=(len(nodes)-1)*h
    assert T==real(row['stop'])
    def kernel(t):
        return mp.re(sum(a*mp.exp(-b*t) for a,b in zip(c,z)))
    q=sum((1+real(v))*kernel(j*h)*(h/2 if j in (0,len(nodes)-1) else h)
          for j,v in enumerate(nodes))
    # Bound derivative moduli independently with complex absolute values.
    def end(t,j):
        result=0
        for i in range(j+1):
            r=j-i
            if t==0 and r%2:continue
            moment=real(M[r]) if r else (mp.mpf('.75') if not t else 2)
            result+=comb(j,i)*moment*abs(mp.re(sum(a*(-b)**i*mp.exp(-b*t) for a,b in zip(c,z))))
        return result
    m=int(row['order'])
    edge=sum(abs(mp.bernoulli(j))*h**j/mp.factorial(j)*(end(0,j-1)+end(T,j-1)) for j in range(2,m+1,2))
    def weight(j):
        if not j:return 1
        value=sum(abs(a)*abs(b)**j/b.real for a,b in zip(c,z))
        if len({u.real for u in z})==1:
            r=z[0].real
            v=[a*(-b)**j for a,b in zip(c,z)]
            square=sum(mp.re(p*q/(x+y-r)+p*q.conjugate()/(x+y.conjugate()-r))/2
                       for p,x in zip(v,z) for q,y in zip(v,z))
            value=min(value,mp.sqrt(square/r))
        return value
    rem=abs(mp.bernoulli(m))*h**m/mp.factorial(m)*sum(comb(m,j)*weight(j)*(real(M[m-j]) if j<m else 2) for j in range(m+1))
    assert 0<=q-real(row['trap_plus_one_lower'])<mp.mpf('1.0001e-12')
    assert edge<=real(row['edge_upper']) and rem<=real(row['rem_upper'])
    assert q-1-edge-rem>=real(row['normalized_lower'])
    assert norm*(q-1-edge-rem)>=real(row['original_lower'])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    data=read(HERE/'nodes.csv')
    with (HERE/'bounds.csv').open() as f:rows=list(csv.DictReader(f))
    assert {(int(r['R']),r['test']) for r in rows}=={(R,k) for R in range(5,16) for k,_ in tests()}
    for row in rows:check(row,data)
    print('Independent quadrature checks passed:',len(rows))
