"""Outward-rounded Laplace polynomial quadrature for signed half-line data."""
import csv,sys
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
from functools import cache

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第二轮/频率/严格核验'))
from gamma_bound import M,H,decimal,sqrt_up

# Exact Gaussian rationals except for exponentials. Radius uses |x|+|y|.
def mul(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c

def add(z,w):
    return z[0]+w[0],z[1]+w[1]

def scale(z,c):
    return z[0]*c,z[1]*c

def reciprocal(z):
    a,b=z
    return a/(a*a+b*b),-b/(a*a+b*b)

def size(z):
    return abs(z[0])+abs(z[1])

ONE=(F(1),F(0))
ZERO=(F(0),F(0))
GRID=10**38

def snap(z):
    return tuple(int(v*GRID) for v in z)

@cache
def step(lam):
    z=scale(lam,-H)
    assert size(z)<=2 and z[0]<0
    # Taylor degree 80, tail < one unit. t is a multiple of H.
    assert F(2)**81/factorial(81)/(1-F(2,82)) < F(1,GRID)
    v=ONE
    for j in range(80,0,-1):
        v=add(ONE,scale(mul(v,z),F(1,j)))
    return snap(v)

@cache
def powers(lam,n):
    u=step(lam)
    path=[(GRID,0)]
    for j in range(1,n+1):
        a,b=mul(path[-1],u)
        path.append((a//GRID,b//GRID))
    # Each true step is contractive, the approximate iterate has norm <=2.
    # Step error <=3 units, subsequent round <=2. Induction gives 8j units.
    assert 8*n<GRID
    return path

def real_pair(a=F('2.3'),b=F('2.7')):
    assert 0<a<b
    return [((F(a),F(0)),ONE),((F(b),F(0)),scale(ONE,-1))]

def square(a,b,coeff):
    # exp(-a*s) * |sum_j c_j exp(i*j*b*s)|**2
    a,b=F(a),F(b)
    terms=[]
    for j in range(len(coeff)):
        c=ZERO
        for i in range(len(coeff)-j):
            u,v=coeff[i]
            c=add(c,mul((u,-v),coeff[i+j]))
        terms.append(((a,-b*j),scale(c,1 if j==0 else 2)))
    return terms

def integrate(R,nodes,terms):
    # g(t)=Re sum c exp(-lambda*t), normalized to mass one in physical time.
    mass=sum(mul(c,reciprocal(z))[0] for z,c in terms)
    assert mass>0
    den=mass*R**2
    n=len(nodes)-1
    assert nodes[0]==-F(1,4) and all(-1<=w<=1 for w in nodes)
    # Common fixed grid for the nonnegative lower bound W+1.
    y=[int((v+1)*GRID)*(1 if j in (0,n) else 2) for j,v in enumerate(nodes)]
    sum_lower=F(0)
    left,right,rounding=([F(0)]*8 for _ in range(3))
    deriv=[[] for _ in range(9)]
    L1=[F(1)]+[F(0)]*8
    for z,c in terms:
        lam=scale(z,F(1,R**2))
        c=scale(c,1/den)
        path=powers(lam,n)
        coeff=snap(c)
        # Each coefficient error <=2 units. Each exponential <=1 in modulus.
        partial=sum(v*mul(coeff,x)[0] for v,x in zip(y,path))
        err=(2+size(c)*8*n+F(16*n,GRID))/GRID
        sum_lower+=H/2*(F(partial,GRID**3)-F(sum(y),GRID)*err)
        # |g^(j)(T)| via the actual exponential at the endpoint, outward.
        end=scale(path[-1],F(1,GRID))
        d=c
        for j in range(9):
            if j<8:
                left[j]+=d[0]
                right[j]+=mul(d,end)[0]
                rounding[j]+=size(d)*F(8*n,GRID)
            if j:
                L1[j]+=size(d)/lam[0]
                deriv[j].append((lam,d))
            d=scale(mul(d,lam),-1)
    right=[abs(x)+e for x,e in zip(right,rounding)]
    # Cauchy with an exponential weight. Real Fourier series in both directions.
    if len({z[0] for z,_ in terms})==1:
        for j in range(1,9):
            full=[]
            for (a,b),(u,v) in deriv[j]:
                full.extend([(b,(u/2,v/2)),(-b,(u/2,-v/2))])
            second=sum(mul(mul(c,d),reciprocal((a,b+h)))[0]
                       for b,c in full for h,d in full)
            L1[j]=min(L1[j],sqrt_up(second/a))
    Y=[F(2)]+M[1:]
    Y0=[F(3,4)]+[M[i] if i%2==0 else F(0) for i in range(1,9)]
    edge=F(0)
    offers=[]
    for m,B in [(2,12),(4,720),(6,30240),(8,1209600)]:
        factor=H**m/B
        edge+=factor*sum(comb(m-1,j)*(abs(left[j])*Y0[m-1-j]+right[j]*Y[m-1-j]) for j in range(m))
        rem=factor*sum(comb(m,j)*L1[j]*Y[m-j] for j in range(m+1))
        offers.append((edge+rem,m,edge,rem))
    cost,m,edge,rem=min(offers)
    lower=sum_lower-1-cost
    return [m,decimal(sum_lower),decimal(edge,True),decimal(rem,True),decimal(lower),decimal(mass*lower)]


def read(path):
    nodes={}
    with path.open() as f:
        for r in csv.DictReader(f):
            data=nodes.setdefault(int(r['d']),[])
            assert F(r['t'])==len(data)*H
            data.append(F(r['W_lower']))
    return nodes


def region(data,R):
    return [sum(row)/R for row in zip(*(data[d] for d in range(R,2*R)))]


def tests():
    yield 'real',real_pair()
    yield 'm1',square('2.92','4.53',[(109,0),(-91,60)])
    yield 'm2',square('3.75','5.5',[(10,0),(-9,14),(-4,-9)])
    yield 'm3',square('4.5','6.75',[(10,0),(-6,19),(-17,-10),(7,-7)])
    yield 'm4',square('7.5','8.25',[(10,0),(-6,22),(-26,-10),(11,-20),(7,7)])
    yield 'm6',square(6,'8.5',[(10,0),(5,22),(-28,19),(-31,-21),(7,-33),(23,-4),(4,9)])


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    data=read(HERE/'nodes.csv')
    with (HERE/'bounds.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('R stop test order trap_plus_one_lower edge_upper rem_upper normalized_lower original_lower'.split())
        for R in range(5,(max(data)+1)//2+1):
            samples=region(data,R)
            for tag,terms in tests():
                result=integrate(R,samples,terms)
                w.writerow([R,(len(samples)-1)*H,tag,*result])
                print(R,tag,result[-2:],flush=True)

if __name__=='__main__':main()
