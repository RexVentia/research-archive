"""Certified binary entropy and Bloch-cap separation at q_A,q_B <= 1/128.

All comparisons use fractions; no floating-point routines or logarithm libraries
are used to establish the sign. The conditional physical consequences are in
moment-proof.md. Run with python verify_gap.py.
"""
from fractions import Fraction as F
from math import isqrt

ZERO, ONE = F(0), F(1)

def certified_log(x):
    """Lower and upper rational bounds for log(x), x>0, via binary reduction."""
    assert x>0
    r, e = x, 0
    while r < 1:
        r *= 2
        e -= 1
    while r >= 2:
        r /= 2
        e += 1
    def positive_series(y):
        a = (y-1)/(y+1)
        p, s = a, ZERO
        for n in range(32):
            s += p/(2*n+1)
            p *= a*a
        return 2*s, 2*s+2*p/(65*(1-a*a))
    rlo,rhi=positive_series(r)
    llo,lhi=positive_series(F(2))
    return rlo+min(e*llo,e*lhi),rhi+max(e*llo,e*lhi)

def entropy(x):
    lx,ux=certified_log(x)
    ly,uy=certified_log(1-x)
    return -x*ux-(1-x)*uy,-x*lx-(1-x)*ly

def main():
    q=F(1,128)
    # sqrt(3*q*(1-q)) = sqrt(381)/128, rounded upwards.
    precision=10**9
    sqrt381upper=F(isqrt(381*precision**2)+1, precision)
    zlower=(1-2*q)/2 - sqrt381upper/128
    assert 0<zlower<1
    half=(1-zlower)/2
    lower=certified_log(F(2))[0]-entropy(q)[1]-entropy(half)[1]
    assert lower>F(13,1000)
    print('lower bound on z_B:',float(zlower))
    print('certified gap > 13/1000 nats; unrounded lower bound approximately',float(lower))
if __name__=='__main__':
    main()
