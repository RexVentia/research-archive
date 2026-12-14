"""Exact integer replay in a finite set of tilted-basis spin configurations.

The certificate charges the full half-line residual, including edges leaving
the retained set. No finite-volume estimate or floating-point input is used.
"""
from fractions import Fraction as F
from math import factorial, isqrt
import json

GRID = 10**22
ORDER = 15
STEPS = 16
TIME = F(5, 2)
SITE = 1


def sqrt_up(x):
    assert x >= 0
    k = isqrt(x.numerator * GRID**2 // x.denominator)
    return F(k + (k*k*x.denominator < x.numerator*GRID**2), GRID)


def masks(radius):
    """Generate bit masks A with sum(j*j for j in A) <= radius**2."""
    def grow(start, budget, mask):
        yield mask
        for j in range(start, isqrt(budget)+1):
            yield from grow(j+1, budget-j*j, mask | (1 << j))

    return list(grow(0, radius**2, 0))


def exchange_targets(mask):
    walls = mask ^ (mask >> 1)
    while walls:
        bit = walls & -walls
        yield mask ^ (3*bit)
        walls -= bit


def build(states, pnum):
    """Sparse integer representation of 4K, including the first omitted layer.

    The physical coefficient equals the stored one times sqrt(weight).
    In the p=1/4 case the weight is three on odd particle sectors.
    """
    index = {mask: i for i, mask in enumerate(states)}
    edges = []
    for col, mask in enumerate(states):
        diagonal = (4-pnum) if mask & 1 else pnum
        coupling = 2 if pnum == 2 else (3 if mask.bit_count() % 2 else 1)
        edges.append((index[mask ^ 1], col, -coupling))
        for other in exchange_targets(mask):
            edges.append((index.setdefault(other, len(index)), col, -2))
            diagonal += 2
        edges.append((col, col, diagonal))
    weights = [3 if pnum == 1 and m.bit_count() % 2 else 1 for m in index]
    return edges, weights


def length(re, im, weights):
    return sqrt_up(sum(w*(a*a+b*b) for a,b,w in zip(re,im,weights,strict=True)))


def evolve(states, pnum):
    edges, weights = build(states, pnum)
    size = len(states)
    full = len(weights)
    real = [GRID] + [0]*(size-1)
    imag = [0]*size
    denominator = (4*STEPS)**ORDER * factorial(ORDER)
    factors = [denominator // ((4*STEPS)**k * factorial(k)) for k in range(ORDER+1)]
    outside = inside = F(0)
    assert (TIME*STEPS).denominator == 1
    for _ in range(int(TIME*STEPS)):
        sums_re = [0]*size
        sums_im = [0]*size
        for k, factor in enumerate(factors):
            for i in range(size):
                sums_re[i] += factor*real[i]
                sums_im[i] += factor*imag[i]
            # -i 4K applied to the kth coefficient before dropping exterior entries.
            nxt_re = [0]*full
            nxt_im = [0]*full
            for row,col,value in edges:
                nxt_re[row] += value*imag[col]
                nxt_im[row] -= value*real[col]
            integrated = F(factor, denominator*GRID*4*STEPS*(k+1))
            outside += integrated*length(nxt_re[size:],nxt_im[size:],weights[size:])
            real, imag = nxt_re[:size], nxt_im[:size]
            if k == ORDER:
                inside += integrated*length(real,imag,weights[:size])
        # Floor to the integer numerator grid, charging every rounded component.
        real = [x // denominator for x in sums_re]
        imag = [x // denominator for x in sums_im]
    rounding = TIME*STEPS*sqrt_up(2*sum(weights[:size]))/GRID
    return real, imag, weights[:size], outside, inside+rounding


def entropy_loss(x):
    """Enclose ln(2)-h((1-x)/2) by its nonnegative series with a geometric tail."""
    assert 0 <= x < 1
    terms = 150
    loss = sum(x**(2*k)/(2*k*(2*k-1)) for k in range(1,terms+1))
    remainder = x**(2*terms+2)/((2*terms+2)*(2*terms+1)*(1-x*x))
    return loss, loss+remainder


def interval(x, error):
    scale = 10**12
    low = max(F(0),F(((x-error)*scale).__floor__(),scale))
    high = F(((x+error)*scale).__ceil__(),scale)
    return entropy_loss(low)[0],entropy_loss(high)[1]


def report(x):
    """Decimal lower and upper endpoints, on a 1e-12 grid."""
    scale = 10**12

    def decimal(k):
        sign = '-' if k < 0 else ''
        return f'{sign}{abs(k)//scale}.{abs(k)%scale:012d}'

    return [decimal((x*scale).__floor__()),decimal((x*scale).__ceil__())]


def verify(states, pnum):
    re, im, weights, outside, internal = evolve(states,pnum)
    radius = outside + internal
    low,high = read_gap(states,pnum,re,im,weights,radius,SITE,GRID)
    return low, high, dict(outer_error=report(outside)[1],internal_error=report(internal)[1],
                           delta=[report(low)[0],report(high)[1]])


def read_gap(states,pnum,re,im,weights,radius,site,grid):
    error = radius*(2+radius)
    index = {m:i for i,m in enumerate(states)}
    bit = 1 << site
    axial = sum((-1 if m & bit else 1)*weights[i]*(re[i]**2+im[i]**2)
                for i,m in enumerate(states))
    horizontal = vertical = 0
    for i,m in enumerate(states):
        if m & bit or (m | bit) not in index:
            continue
        j = index[m | bit]
        horizontal += 2*(re[i]*re[j]+im[i]*im[j])
        vertical += 2*(re[i]*im[j]-im[i]*re[j])
    # horizontal and vertical carry an additional sqrt(3) for p=1/4.
    factor = 3 if pnum == 1 else 1
    radial = sqrt_up(F(axial**2 + factor*(horizontal**2+vertical**2), grid**4))
    z = F(axial+3*horizontal,2*grid**2) if pnum == 1 else F(horizontal,grid**2)
    rlo,rhi = interval(radial,error+F(1,GRID))
    zlo,zhi = interval(abs(z),error)
    low, high = rlo-zhi, rhi-zlo
    return low, high


def run(radius):
    states = masks(radius)
    al,ah,a = verify(states,2)
    bl,bh,b = verify(states,1)
    return dict(theta=str(TIME),d=SITE,L=radius,dimension=len(states),A=a,B=b,
                gap=[report(al-bh)[0],report(ah-bl)[1]])


if __name__ == '__main__':
    print(json.dumps([run(radius) for radius in (6,8,10)],indent=2))
