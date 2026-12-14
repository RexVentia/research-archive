"""Strict Gamma-weighted half-line witness, using only rational arithmetic."""
import csv
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
H = F(1,2)
GRID = 10**48


def down(x):
    return F((x*GRID).__floor__(),GRID)


def relative(x,upper=False):
    # Bound even exp(-3000) relatively before multiplying by a large power.
    assert x>0
    grid = 1 << max(0,160+x.denominator.bit_length()-x.numerator.bit_length())
    scaled = x*grid
    return F(scaled.__ceil__() if upper else scaled.__floor__(),grid)


def sqrt_up(x):
    return F(isqrt((x*GRID*GRID).__floor__())+1,GRID)


def derivative_bounds(p):
    # Centered single-chain moments through 16, then two-copy convolution.
    # The first j powers on the tilted product need only the first j sites.
    labels = range(256)
    vectors = [[F(1)]*256]
    for _ in range(8):
        old = vectors[-1]
        vectors.append([((x&1)-p)*old[x]+sum(
            (old[x]-old[x^(3<<j)])/2 for j in range(7)
            if ((x>>j)^(x>>(j+1)))&1) for x in labels])
    prob = [p**x.bit_count()*(1-p)**(8-x.bit_count()) for x in labels]
    mu = [sum(prob[x]*vectors[n//2][x]*vectors[n-n//2][x] for x in labels)
          for n in range(17)]
    nu = [sum(comb(n,j)*mu[j]*mu[n-j] for j in range(n+1)) for n in range(17)]
    return [2*sum(comb(n,j)*sqrt_up(nu[2*j]*nu[2*n-2*j]) for j in range(n+1))
            for n in range(9)]


A = derivative_bounds(F(1,2))
B = derivative_bounds(F(1,4))
# For orders one and two, differentiate the squared Bloch lengths directly.
M1 = 1+sqrt_up(F(3,4))
M2 = 2*(1+2*sqrt_up(F(3,16))+F(1,2)+2*sqrt_up(F(69,256))+F(3,8))
M = [F(1),M1,M2]+[A[n]+B[n] for n in range(3,9)]


def decay(x):
    # Positive Taylor series for exp(x), reciprocal for exp(-x).
    assert x > 0
    if x>12:
        lo,hi = decay(x/2)
        return relative(lo*lo),relative(hi*hi,True)
    term = total = F(1)
    for j in range(1,121):
        term = term*x/j
        total += term
    remainder = term*x/121/(1-x/122)
    return relative(1/(total+remainder)),relative(1/total,True)


def polynomial(x,k):
    return x**(k-1)/factorial(k-1)


def density_l1(rate,k,j):
    if j==0:
        return F(1)
    if j>=k:
        return (2*rate)**j
    # Rodrigues and the squared Laguerre norm against Gamma(k-j).
    return rate**j*sqrt_up(F(1,comb(k-1,j)))


def endpoint(rate,k,x,exp_upper,n):
    # Absolute bound on (density * W)^(n) at x=lambda*t.
    def density_derivative(j):
        poly = sum((-1)**(j-i)*comb(j,i)*polynomial(x,k-i)
                   for i in range(min(j,k-1)+1))
        return rate**(j+1)*exp_upper*abs(poly)
    def witness(j):
        if x==0:
            if j==0:
                return F(1,4)
            if j%2:
                return F(0)
        return M[j]
    return sum(comb(n,j)*density_derivative(j)*witness(n-j) for j in range(n+1))


def integrate(nodes,rate,k):
    step_lo,step_hi = decay(rate*H)
    lo = hi = F(1)
    trap = F(0)
    for j,w in enumerate(nodes):
        assert -1 <= w <= 1
        if j:
            lo,hi = relative(lo*step_lo),relative(hi*step_hi,True)
        x = j*rate*H
        weight = H/2 if j in (0,len(nodes)-1) else H
        trap += down(weight*rate*polynomial(x,k)*w*(lo if w>=0 else hi))
    series = F(1)
    for j in range(k-1,0,-1):
        series = 1+x*series/j
    tail = min(F(1),hi*series)
    boundary = F(0)
    choices = []
    for n,den in ((1,12),(3,720),(5,30240),(7,1209600)):
        boundary += H**(n+1)/den*(endpoint(rate,k,F(0),F(1),n)+endpoint(rate,k,x,hi,n))
        if n>=5:
            order = n+1
            rem = H**order/den*sum(comb(order,j)*density_l1(rate,k,j)*M[order-j]
                                   for j in range(order+1))
            choices.append((boundary+rem,order,boundary,rem))
    cost,order,boundary,remainder = min(choices)
    return order,trap,boundary,remainder,tail,max(F(-1),trap-cost-tail)


def decimal(x,upper=False):
    scale = 10**12
    n = (x*scale).__ceil__() if upper else (x*scale).__floor__()
    return f"{'-' if n<0 else ''}{abs(n)//scale}.{abs(n)%scale:012d}"


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    nodes = {}
    with (HERE/"nodes.csv").open() as stream:
        for row in csv.DictReader(stream):
            data = nodes.setdefault(int(row["d"]),[])
            assert F(row["t"])==len(data)*H
            data.append(F(row["W_lower"]))
    assert set(nodes)==set(range(1,27))
    with (HERE/"gamma_results.csv").open("w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["d2_factor","mean_shift","k","d","stop","order","trapezoid_lower","endpoint_cost_upper",
                         "remainder_upper","tail_mass_upper","average_lower"])
        cases = [(F(1,5),5,(256,),range(1,26)),
                 (F(1,5),0,(32,64,128,256),range(20,26)),
                 (F(1,5),0,(512,),range(25,26)),
                 (F(1,5),0,(1024,),range(20,27)),
                 (F(1,6),0,(32,64,128,256),range(23,25)),
                 (F(1,3),0,(1,2,4,8),range(1,27)),
                 (F(1,2),0,(1,2,4,8),range(1,27)),
                 (F(4,5),0,(1,),range(4,9)),
                 (F(1),0,(1,),range(4,9))]
        for ratio,shift,orders,sites in cases:
            for k in orders:
                positive = []
                for d in sites:
                    data = nodes[d]
                    rate = k/(ratio*d*d+shift)
                    order,trap,edge,rem,tail,lower = integrate(data,rate,k)
                    stop = (len(data)-1)*H
                    assert stop == (50 if d<5 else 135)
                    costs = [decimal(v,True) for v in (edge,rem,tail)]
                    writer.writerow([ratio,shift,k,d,stop,order,decimal(trap),*costs,decimal(lower)])
                    if F(decimal(lower))>0:
                        positive.append(d)
                print(f"mean={ratio}*d^2+{shift}, k={k}",positive,flush=True)


if __name__=="__main__":
    main()
