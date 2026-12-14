"""Integer certificate for the qubit relative entropy of coherence gradient."""
from functools import lru_cache

unit = 10**18
mesh = 2**18
end = 8 * mesh

def ceil_ratio(n, d):
    return -((-n) // d)

@lru_cache(None)
def exp_bounds(k):
    """Bounds on exp(k/mesh), in units of 1/unit, for 0 <= k <= 8 mesh."""
    assert 0 <= k <= end
    # Taylor-expand exp(k/(16 mesh)) through order 24. The remainder
    # is smaller than twice the first omitted positive term.
    lo = hi = term_lo = term_hi = unit
    for j in range(1, 25):
        den = 16 * mesh * j
        term_lo = term_lo * k // den
        term_hi = ceil_ratio(term_hi * k, den)
        lo += term_lo
        hi += term_hi
    hi += 2 * ceil_ratio(term_hi * k, 16 * mesh * 25)
    for _ in range(4):
        lo = lo * lo // unit
        hi = ceil_ratio(hi * hi, unit)
    return lo, hi

def sech_times_x_upper(left, right):
    lo, hi = exp_bounds(left)
    cosh_twice_lo = lo + unit**2 // hi
    return ceil_ratio(2 * right * unit**2, mesh * cosh_twice_lo)

@lru_cache(None)
def x_tanh_lower(k):
    lo, _ = exp_bounds(k)
    return k * unit * (lo**2 - unit**2) // (mesh * (lo**2 + unit**2))

@lru_cache(None)
def twice_x_over_sinh_lower(k):
    if not k:
        return unit
    _, hi = exp_bounds(k)
    return 4 * k * unit**3 * hi**2 // (mesh * (hi**4 - unit**4))

def global_u(left, right):
    if 3 * sech_times_x_upper(left, right) <= 2 * unit:
        return
    assert right > left + 1
    middle = (left+right)//2
    global_u(left, middle)
    global_u(middle, right)

visited = 0
def check(a0, a1, r0, r1):
    global visited
    if a0 > r1:
        return
    visited += 1
    a = sech_times_x_upper(a0, a1)
    r = sech_times_x_upper(r0, r1)
    s = a*a + r*r - 2*x_tanh_lower(a0)*twice_x_over_sinh_lower(r1)
    if 100 * s < 49 * unit**2:
        return
    assert a1-a0 >= 2 and r1-r0 >= 2
    am = (a0+a1)//2
    rm = (r0+r1)//2
    for ll, hh in ((a0, am), (am, a1)):
        for l, h in ((r0, rm), (rm, r1)):
            check(ll, hh, l, h)

if __name__ == '__main__':
    # On x>=8, u(x)<=2 x exp(-x)<=16 exp(-8)<1/100.
    assert 1600 * unit < exp_bounds(end)[0]
    # The interior value A=237/256, R=543/256 proves a matching lower bound.
    a0, r0 = 237*mesh//256, 543*mesh//256
    def sech_times_x_lower(k):
        l, h = exp_bounds(k)
        return 2*k*unit**2 // (mesh*(h+ceil_ratio(unit**2,l)))
    _, eh = exp_bounds(a0)
    tanh_times_a_hi = ceil_ratio(a0*unit*(eh**2-unit**2),
                                mesh*(eh**2+unit**2))
    el, _ = exp_bounds(r0)
    kr_hi = ceil_ratio(4*r0*unit**3*el**2, mesh*(el**4-unit**4))
    gradient2_lo = (sech_times_x_lower(a0)**2 + sech_times_x_lower(r0)**2
                    - 2*tanh_times_a_hi*kr_hi)
    assert 10000**2*gradient2_lo > 6992**2*unit**2
    global_u(0, end)
    # R>=8: u(A)^2+u(R)^2 < (2/3)^2+(1/100)^2 < (7/10)^2.
    assert 4*90000 + 81 < 49*8100
    check(0, end, 0, end)
    print(f'Integer interval check passed in {visited} nonempty rectangles. 0.6992 < optimal gradient bound < 0.7000.')
