"""Check the finite-dimensional generator behind the Bell-minor lower bound exactly."""
from fractions import Fraction as Q
from random import Random


def audit(n, p, seed):
    q = 1-p
    weights = [Q(Random(seed+j).randrange(1,100)) for j in range(1 << n)]
    total = sum(weights)
    weights = [w/total for w in weights]
    indices = range(1 << n)

    def evaluate(vector, sites):
        mask = sum(1 << i for i in sites)
        return sum(vector[x]*q**(x.bit_count()-len(sites))
                   for x in indices if x & mask == mask)

    def dynamics(vector):
        out = [Q(0)]*len(vector)
        for x in indices:
            for j in range(n-1):
                moved = x ^ ((((x >> j) ^ (x >> (j+1))) & 1) * (3 << j))
                out[moved] += vector[x]/2
                out[x] -= vector[x]/2
            out[x | 1] += vector[x]
            out[x] -= vector[x]
        return out

    velocities = dynamics(weights)
    F, dF = evaluate(weights, []), evaluate(velocities, [])
    moments = [evaluate(weights, [i]) for i in range(n)]
    velocities1 = [evaluate(velocities, [i]) for i in range(n)]
    W = F-q*moments[0]
    assert dF == -p*W
    assert velocities1[0] == W+(moments[1]-moments[0])/2
    d2F = evaluate(dynamics(velocities), [])
    assert moments[0]-moments[1] == -2*(dF+d2F)/(p*q)

    def ray(i, j):
        return moments[i]*moments[j]-F*evaluate(weights, [i,j])

    for j in range(1,n):
        derivative = velocities1[0]*moments[j]+moments[0]*velocities1[j]
        derivative -= dF*evaluate(weights,[0,j])+F*evaluate(velocities,[0,j])
        expected = -ray(0,j)
        for i in range(n-1):
            both = {i,i+1} & {0,j}
            if len(both) == 2:
                expected += (moments[0]-moments[j])**2/2
            elif len(both) == 1:
                old, new = both.pop(), ({i,i+1} - {0,j}).pop()
                remain = j if old == 0 else 0
                expected += (ray(remain,new)-ray(0,j))/2
        assert derivative == expected


if __name__ == '__main__':
    for n in range(2,8):
        for p in [Q(1,4),Q(1,2),Q(2,3)]:
            for seed in [2918,5405]:
                audit(n,p,seed)
    print('Exact boundary Rayleigh derivative plus two spectral-gradient equations, all pairs (0,j), lengths 2–7, 3 tilts and 2 generic distributions.')
