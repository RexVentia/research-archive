"""Additional, non-overlapping radius savings. See 半径复核.md for assumptions."""
import csv
from fractions import Fraction as F
from pathlib import Path


OLD = Path(__file__).resolve().parents[2]/"第28格"


def gamma(n):
    return F(n, 2**53-n)


def product(k):
    # At most 2k signed real products per real or imaginary component.
    return F(3,2)*gamma(2*k+3)


def gate(rank, root, polar, target):
    gram = F("3.1e-12")+product(2*rank)*(rank+1)
    assert rank + root*gram < rank+1 < root*root
    assert gram < 2*polar-polar*polar
    # In each checked residual there is one incoming and one outgoing GEMM.
    # A projection W*B can have inner dimension 2*rank.
    mul = product(2*rank)*root*F("1.011")
    norm = F("0.101")*gamma(2*(2*rank)**2+8)
    bound = 2*(F("1.011")*polar+mul)+norm+F("1e-12")
    assert bound < target
    return bound


def verify_constants():
    gate(48,8,F("2.5e-12"),F("1e-11"))
    gate(150,13,F("9.2e-12"),F("3e-11"))
    # Mixed overlap transfer for two rank <=112 reference states.
    gram = F("3.1e-12")+product(224)*113
    polar = F("6e-12")
    assert gram < 2*polar-polar*polar and 112+11*gram < 113
    site = ((2*polar+polar**2)*F("1.001")
            +4*product(112)*121*F("1.001")+F("1e-14"))
    assert 2*(113*site*F("1.011")**2+F("2e-10"))+F("1e-11") < F("9e-9")


def early_credit():
    # Original 72-site sweep.py / refine.py pad by 8e-11 and 1.6e-10
    # per gate, respectively. Leave a grid margin.
    return (40*144*2*(71+1)*F("6.9e-11")
            +10*192*2*(71+1)*F("1.49e-10"))


def extra_credit(steps):
    """Additional refund for 114 sites after rounding28.post_saving or its
    50-to-100 counterpart. 'steps' counts full symmetric sweeps. Require
    rank <=150, step size <=1/12 and each raw cumulative ledger below .09.
    """
    assert steps >= 0 and F(steps).denominator == 1
    # Baseline retained 5.01e-10 in the projected term and 3e-9 in
    # the discarded term. For the latter refund once per half sweep.
    return steps*2*(113*F("4.70e-10")+F("2.969e-9"))


def distance_credit(p):
    path = OLD/f"transfer100_{p}.csv"
    with path.open() as f:
        row = next(csv.DictReader(f))
    sq = F(row["squared_distance_raw"])
    baseline = F(row["distance_upper"])
    assert F(row["squared_distance_pad"]) == F("8e-8")
    assert baseline**2 >= sq+F("8e-8")
    # Recover only a rounded-down amount. Compare squares over rationals.
    saving = {2:F("0.0000156"),1:F("0.0000324")}[p]
    assert baseline-saving > 0 and (baseline-saving)**2 >= sq+F("9e-9")
    return saving


def credit135(p):
    """Deduct once from the original dressed 135 radius of preparation p.
    This requires the improve50 -> transfer100 -> high28 reference path.
    """
    verify_constants()
    return early_credit()+extra_credit(50*36+35*32)+distance_credit(p)
