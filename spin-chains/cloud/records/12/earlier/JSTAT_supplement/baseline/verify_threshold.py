"""Enclose the first entropy crossing for the worked example with interval arithmetic."""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import csv
from mpmath import iv

iv.dps = 45
ROOT = Path(__file__).resolve().parent
PA, PB = Fraction(1, 10), Fraction(1, 2)
UA, UB = Fraction(9, 100), Fraction(49, 400)


def enclosure(q):
    return iv.mpf(q.numerator) / q.denominator


@lru_cache(maxsize=None)
def entropy_at(q):
    if q == 0:
        return iv.mpf(0)
    z = enclosure(q)
    return -z * iv.ln(z) - (1 - z) * iv.ln(1 - z)


def eigenvalue(d):
    return 2 * d / (1 + iv.sqrt(1 - 4 * d))


@lru_cache(maxsize=None)
def entropy_from_det(q):
    if q == 0:
        return iv.mpf(0)
    z = eigenvalue(enclosure(q))
    return -z * iv.ln(z) - (1 - z) * iv.ln(1 - z)


def det(x, p, u):
    return x * (p - u - p * p * x)


def det_bounds(a, b, p, u):
    ends = [det(a, p, u), det(b, p, u)]
    vertex = (p - u) / (2 * p * p)
    return min(ends), det(vertex, p, u) if a <= vertex <= b else max(ends)


def gap_lower(a, b):
    # h is increasing up to 1/2, and h(lambda_minus) increases with determinant.
    upper_a = det_bounds(a, b, PA, UA)[1]
    lower_b = det_bounds(a, b, PB, UB)[0]
    return (entropy_at(PA * a) - entropy_at(PB * b)
            - entropy_from_det(upper_a) + entropy_from_det(lower_b))


def delta_derivative(x, p, u):
    p, u = enclosure(p), enclosure(u)
    z = eigenvalue(x * (p - u - p * p * x))
    def entropy_derivative(y):
        return iv.ln((1-y)/y)
    return p * entropy_derivative(p*x) - (p-u-2*p*p*x) * entropy_derivative(z) / (1-2*z)


def main():
    left, right = Fraction('0.00533373'), Fraction('0.00533374')
    assert gap_lower(left, left) < 0 < gap_lower(right, right)
    x = iv.mpf([enclosure(left).a, enclosure(right).b])
    derivative = delta_derivative(x, PA, UA) - delta_derivative(x, PB, UB)
    assert derivative > 0
    intervals = [(right, Fraction(1))]
    verified = 0
    while intervals:
        a, b = intervals.pop()
        if gap_lower(a, b) > 0:
            verified += 1
            continue
        if b-a < Fraction(1, 10**15):
            raise ArithmeticError('unable to certify an interval')
        middle = (a+b)/2
        intervals.extend([(a, middle), (middle, b)])
    output = ROOT/'results'/'entropy_bracket.csv'
    with output.open('w', newline='') as f:
        table = csv.writer(f)
        table.writerow(['root_lower','root_upper','derivative_lower','derivative_upper','positive_intervals'])
        table.writerow([float(left),float(right),float(derivative.a),float(derivative.b),verified])
    print(output.name, 'positive intervals', verified, 'root derivative enclosure', derivative)


if __name__ == '__main__':
    main()
