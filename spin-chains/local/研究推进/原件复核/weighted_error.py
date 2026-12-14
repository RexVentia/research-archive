"""Exact certificate for the weighted fixed-sector reduction at T=135."""

import csv
from fractions import Fraction as Q
from io import StringIO
from math import comb, factorial
from pathlib import Path
from zipfile import ZipFile


def main():
    n, k, r, t = 1180, 550, 545, 135
    assert r <= min(k, n - k)
    tail = Q(t**r, factorial(r)) / (1 - Q(t, r + 1))
    rms_tail_cap = Q(1, 10**38)
    quad_cap = Q(4, 10**14)
    distance_cap = Q(1, 2**43)
    for p in (Q(1, 2), Q(1, 4)):
        # Right-endpoint products bound all integer multiples of this chain.
        endpoint = max(p**r * Q(comb(n-1, r), comb(k-1, r)),
                       (1-p)**r * Q(comb(n-1, r), comb(n-k-1, r)))
        e_upper = sum(Q(1, factorial(j)) for j in range(10)) + Q(11, 10*factorial(10))
        assert e_upper < Q(2719, 1000)
        assert endpoint >= 1 and (Q(2719, 1000)*t/r)**(2*r)*endpoint < Q(1, 25000)**2
        second_moment = Q(0)
        max_weight = Q(0)
        for j in range(r + 1):
            hyper = Q(comb(k, j) * comb(n-k, r-j), comb(n, r))
            bino = comb(r, j) * p**j * (1-p)**(r-j)
            weight = bino / hyper
            second_moment += bino * weight
            max_weight = max(max_weight, weight)
        assert tail**2 * second_moment < rms_tail_cap**2
        assert tail**2 * max_weight < quad_cap
        weighted = 2*rms_tail_cap + quad_cap
        # sqrt(p*(1-p)) >= 2/5 for both tilts.
        assert p*(1-p) >= Q(4, 25)
        dy = 2*tail + weighted
        dm = 2*tail + Q(5, 2)*weighted
        assert dy**2 + dm**2 < distance_cap**2
        print(f"p={p}: checked delta < 2^-43")
    # e^(7/10)>2 from its first four nonnegative terms, so ln(2)<7/10.
    assert sum(Q(7, 10)**j / factorial(j) for j in range(4)) > 2
    gap_cap = 4*distance_cap*(1 + 43*Q(7, 10))
    assert gap_cap < Q(142, 10**13)
    archive = Path(__file__).resolve().parents[2]/"资料库原件"/"XXX_Fixed_Sector_Replay.zip"
    member = "XXX_Fixed_Sector_Replay/continuation/inputs/witnesses_1_to_27.csv"
    with ZipFile(archive) as z:
        rows = list(csv.DictReader(StringIO(z.read(member).decode())))
    assert [int(row["d"]) for row in rows] == list(range(1, 28))
    assert all(Q(row["theta"]) <= t and Q(row["gap_upper_nat"]) + gap_cap < 0 for row in rows)
    print(f"N={n}, k={k}, M={r-1}, T={t}: gap error < 1.42e-11 nat; 27 sign transfers checked.")
    print("Uniform scaled-family trace distance bound: delta < 12*(1/25000)^L.")


if __name__ == "__main__":
    main()
