"""Rational binary64 error ledger for the two uninterrupted 114-site segments."""
from fractions import Fraction as F
from functools import cache


def gamma(k):
    return F(k,2**53-k)


def check_gate(rank, root, polar, allowance):
    # root exceeds sqrt(rank+1). The computed Gram defect is checked at every gate.
    gram_factor = 4*gamma(16*rank)
    assert root**2 > rank+1
    gram_error = F('3.1e-12')+gram_factor*(rank+1)
    assert rank+root*gram_error < rank+1
    # ||W-polar(W)|| <= 1-sqrt(1-gram_error).
    assert 0 < polar < 1 and gram_error <= 2*polar-polar**2
    product_error = gram_factor*root*F('1.011')
    # Two polar repairs and two GEMMs, then the measured residual norm.
    norm_error = F('2.03')*4*gamma(2*(2*rank)**2+8)
    # Local phases, gate application, complex subtraction, final scalar operations.
    scalar_error = F('1e-12')
    bound = 2*(F('1.011')*polar+product_error)+norm_error+scalar_error
    assert bound < allowance
    return bound


@cache
def post_saving(steps):
    assert steps>=0 and F(steps).denominator==1
    check_gate(150,13,F('8.3e-11'),F('5e-10'))
    return steps*2*(113*F('2.499e-9')+(113+11)*F('1e-9'))


@cache
def recovered_radius(t):
    assert 100 <= t <= 135 and ((t-100)*32).denominator == 1
    check_gate(80,10,F('2.6e-11'),F('2e-10'))
    # Refund only the linear range-error part, leaving the entire discard ledger.
    # Keep another 1e-12 per gate on top of the proved allowances.
    early = 50*32*2*113*F('0.999e-9')
    return early+post_saving((t-100)*32)


if __name__=='__main__':
    print('per-preparation radius saving at theta=133.5',float(recovered_radius(F(267,2))))
