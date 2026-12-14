"""Exact enclosure of the one-qubit scalar inequality in sharp_variance.md."""

from fractions import Fraction
from functools import lru_cache


GRID = 10**17
LOG_TERMS = 17
ALPHA = Fraction(3, 4)
KAPPA_LOWER = Fraction(43922, 100000)
R_START = Fraction(17, 20)
R_END = Fraction(199, 200)


def round_down(value):
    return Fraction(value.numerator * GRID // value.denominator, GRID)


def round_up(value):
    return -round_down(-value)


def log_between_one_and_two(value):
    assert 1 <= value <= 2
    ratio = (value - 1) / (value + 1)
    series = 2 * sum(
        (ratio ** (2 * j + 1) / (2 * j + 1) for j in range(LOG_TERMS)),
        Fraction(0),
    )
    first_omitted = 2 * LOG_TERMS + 1
    remainder = 2 * ratio**first_omitted / (first_omitted * (1 - ratio**2))
    return round_down(series), round_up(series + remainder)


LOG_TWO = log_between_one_and_two(Fraction(2))


@lru_cache(maxsize=None)
def atanh_bounds(value):
    assert 0 <= value < 1
    argument = (1 + value) / (1 - value)
    exponent = 0
    while argument > 2:
        argument /= 2
        exponent += 1
    low, high = log_between_one_and_two(argument)
    return (
        round_down((exponent * LOG_TWO[0] + low) / 2),
        round_up((exponent * LOG_TWO[1] + high) / 2),
    )


def certify():
    trial = Fraction(5, 6)
    assert (1 - trial**2) * atanh_bounds(trial)[0] ** 2 > KAPPA_LOWER
    start_low = atanh_bounds(R_START)[0]
    assert R_START * start_low > 1
    assert (1 - R_START**2) * (2 * start_low / R_START - 1) >= ALPHA * R_START**2
    assert (1 - R_END**2) * atanh_bounds(R_END)[1] ** 2 < (1 - ALPHA) * KAPPA_LOWER

    rectangles = [(R_START, R_END, Fraction(0), R_END)]
    leaves = 0
    largest = Fraction(0)
    while rectangles:
        r_low, r_high, z_low, z_high = rectangles.pop()
        z_high = min(z_high, r_high)
        if z_low > z_high:
            continue
        a_low, a_high = atanh_bounds(r_low)
        b_high = atanh_bounds(z_high)[1]
        k_high = b_high / z_high if z_high else Fraction(1)
        bracket = 2 * (a_low / r_low) / k_high - 1
        h_upper = ALPHA * (r_high**2 - z_low**2) - (1 - r_high**2) * bracket
        upper = (1 - r_low**2) * a_high**2 + b_high**2 * max(Fraction(0), h_upper)
        if upper < KAPPA_LOWER:
            leaves += 1
            largest = max(largest, upper)
        elif 5 * (r_high - r_low) >= 3 * (z_high - z_low):
            midpoint = (r_low + r_high) / 2
            rectangles.extend(((r_low, midpoint, z_low, z_high), (midpoint, r_high, z_low, z_high)))
        else:
            midpoint = (z_low + z_high) / 2
            rectangles.extend(((r_low, r_high, z_low, midpoint), (r_low, r_high, midpoint, z_high)))
    upper_nano = -((-largest.numerator * 10**9) // largest.denominator)
    print(f"Accepted rectangles: {leaves}")
    print(f"Upper bound over accepted rectangles, rounded upward: {upper_nano}/1000000000")


if __name__ == "__main__":
    certify()
