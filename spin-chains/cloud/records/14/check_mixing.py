"""Physical one-particle and one-hole row sums vs their half-line spectral formula."""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import erf


def spectral(r, d, time):
    def integrand(k):
        if r == -1:
            amp = np.sin((d + .5) * k) / np.sin(k / 2)
        else:
            amp = ((1 - r) * (np.sin((d + 1) * k) - r * np.sin(d * k))
                   / np.tan(k / 2) / (1 + r * r - 2 * r * np.cos(k)))
        return amp / np.pi * np.exp(-1j * time * (1 - np.cos(k)))
    args = dict(epsabs=2e-10, limit=2000)
    ans = (quad(lambda k: integrand(k).real, 0, np.pi, **args)[0]
           + 1j * quad(lambda k: integrand(k).imag, 0, np.pi, **args)[0])
    if r == 3:
        ans += (1 + 1 / r) * float(r) ** (-d) * np.exp(2j * time / 3)
    return ans


def sparse(r, d, time):
    n = int(d + 2 * time + 80)
    diag = np.ones(n)
    diag[0] = .5 + (1 - r) / 2
    diag[-1] = .5
    hop = -.5 * np.ones(n - 1)
    h = diags([hop, diag, hop], [-1, 0, 1], format='csr')
    return expm_multiply(-1j * time * h, np.ones(n))[d]


if __name__ == "__main__":
    rows = []
    for d, time in [(0, 1), (1, 4), (4, 8), (8, 32), (16, 128), (32, 512)]:
        val = [spectral(r, d, time) for r in [-1, 3]]
        delta = max(abs(v - sparse(r, d, time)) for v, r in zip(val, [-1, 3]))
        assert delta < 1e-8
        s = d / np.sqrt(time)
        f = erf(np.exp(-1j * np.pi / 4) * s / np.sqrt(2))
        rows.append((d, time, s, abs(1 - val[0] * val[1]), abs(1 - f * f), delta))
    dest = Path(__file__).with_name('scattering_checks.csv')
    with dest.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['d', 'time', 'scaled_distance', 'extreme_minor_abs',
                         'limiting_minor_abs', 'sparse_vs_integral_max_abs'])
        writer.writerows(rows)
