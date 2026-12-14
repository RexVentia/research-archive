"""Exact arithmetic checks for the spin-quench spectral-weight bounds."""
from fractions import Fraction as F
from math import isqrt


def sqrt_bounds(x):
    n = isqrt(x.numerator * 10**36 // x.denominator)
    return F(n, 10**18), F(n + 1, 10**18)


def atan_bounds(q, pairs):
    lo = sum((-1)**i * q**(2*i+1) / (2*i+1) for i in range(2*pairs))
    return lo, lo + q**(4*pairs+1)/(4*pairs+1)


def constants():
    a,b=atan_bounds(F(1,5),10)
    c,d=atan_bounds(F(1,239),5)
    pi_low,pi_high=16*a-4*d,16*b-4*c
    h_lo=sqrt_bounds(2/pi_high)[0]
    h_hi=sqrt_bounds(2/pi_low)[1]
    # -log(1-p) at p=1/4, via 2 atanh(1/7).
    z=F(1,7)
    log_lo=2*sum(z**(2*j+1)/(2*j+1) for j in range(15))
    log_hi=log_lo+2*z**31/31/(1-z**2)
    r=2-sqrt_bounds(F(2))[1]
    def lo_a(p):
        return h_lo*(p+p*p*r/2)
    b_hi=h_hi*log_hi
    A_lower=lo_a(F(1,2))**2/4
    B_upper=(b_hi+sqrt_bounds(b_hi*b_hi-lo_a(F(1,4))**2)[1])**2/4
    assert A_lower>F('0.05229') and B_upper<F('0.02440')
    assert A_lower-B_upper>F('0.02790')
    print('spectral edge exponents A lower / B upper / difference lower')
    print(*[f'{float(v):.12f}' for v in (A_lower,B_upper,A_lower-B_upper)])


def exchange(mask,j):
    return mask ^ ((((mask>>j) ^ (mask>>(j+1))) & 1) * (3<<j))


def transition_identity(n):
    # D(eta,S)=1 iff all colored sites S are empty in eta.
    # Compare 2*L_killed(eta) D to 2*L_injected(S) D at every configuration pair.
    rng=range(1<<n)
    nbr=[[exchange(mask,j) for j in range(n-1)] for mask in rng]
    for eta in rng:
        for mask in rng:
            dual=int((eta&mask)==0)
            a=sum(int((other&mask)==0)-dual for other in nbr[eta])-2*(eta&1)*dual
            b=sum(int((eta&other)==0)-dual for other in nbr[mask])+2*(int((eta&(mask|1))==0)-dual)
            assert a==b


def check_moments(n, degree, p):
    rng=list(range(1<<n))
    nbr=[[exchange(mask,j) for j in range(n-1)] for mask in rng]
    w=[p**i.bit_count()*(1-p)**(n-i.bit_count()) for i in rng]
    f=[F(1)]*len(rng)
    g=[(1-p)**i.bit_count() for i in rng]
    for j in range(degree+1):
        assert sum(x*y for x,y in zip(w,f))==g[0]
        f=[sum((f[k]-f[i])/2 for k in nbr[i])-(i&1)*f[i] for i in rng]
        g=[sum((g[k]-g[i])/2 for k in nbr[i])+g[i|1]-g[i] for i in rng]


if __name__=='__main__':
    constants()
    for n in range(1,7):
        transition_identity(n)
        for p in (F(1,4), F(1,2)):
            check_moments(n,14,p)
    print('all 5,460 local generator entries tested; moments 0–14 for both tilts and N=1…6')
