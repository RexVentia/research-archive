"""Zero-time checks for tilted product states and a finite Dicke state."""

import json
import math
import platform
from fractions import Fraction

import numpy as np
import scipy
from scipy.linalg import eigvalsh


def entropy(matrix):
    eigenvalues = eigvalsh(matrix)
    if eigenvalues.min() < -1e-12:
        raise ValueError("Negative density-matrix eigenvalue")
    positive = eigenvalues[eigenvalues > 1e-15]
    return float(-np.dot(positive, np.log(positive)))


def product_vector(size, p):
    amplitudes = [
        math.sqrt(float(p**state.bit_count() * (1 - p)**(size - state.bit_count())))
        for state in range(2**size)
    ]
    return np.array(amplitudes)


def initial_asymmetry(p):
    state = product_vector(1, p)
    density = np.outer(state, state)
    return entropy(np.diag(np.diag(density))) - entropy(density)


def reweight_initial_block(n, m, size, p):
    # Rows describe the observed spins; columns describe their complement.
    state = np.array([int(x.bit_count() == m) for x in range(2**n)])
    amplitudes = state.reshape(2**size, -1) / math.sqrt(math.comb(n, m))
    reduced = amplitudes @ amplitudes.T
    weighted = np.zeros_like(reduced)
    product = product_vector(size, p)
    target = np.outer(product, product)
    numbers = np.array([x.bit_count() for x in range(2**size)])
    target[numbers[:, None] != numbers[None, :]] = 0
    for k in range(size + 1):
        hyper = Fraction(math.comb(size, k) * math.comb(n-size, m-k), math.comb(n, m))
        binom = math.comb(size, k) * p**k * (1-p)**(size-k)
        sector = np.ix_(numbers == k, numbers == k)
        weighted[sector] = float(binom/hyper) * reduced[sector]
    return float(np.max(np.abs(weighted - target)))


def main():
    tilt_a, tilt_b = Fraction(1, 2), Fraction(1, 4)
    delta_a, delta_b = map(initial_asymmetry, (tilt_a, tilt_b))
    gap = delta_a - delta_b
    exact = math.log(2) + 0.25 * math.log(0.25) + 0.75 * math.log(0.75)
    n, m, size = 8, 3, 3
    errors = [reweight_initial_block(n, m, size, p) for p in (tilt_a, tilt_b)]
    tolerance = 1e-12
    if gap <= 0 or max(abs(gap - exact), *errors) > tolerance:
        raise RuntimeError("Baseline mismatch")
    print(json.dumps({
        "status": "passed",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "time_theta": 0,
        "entropy_unit": "nat",
        "delta_A": delta_a,
        "delta_B": delta_b,
        "gap_A_minus_B": gap,
        "gap_abs_error_vs_binary_entropy": abs(gap - exact),
        "dicke_example": {"sites": n, "excitations": m, "block_sites": size},
        "max_block_entry_error_A": errors[0],
        "max_block_entry_error_B": errors[1],
        "tolerance": tolerance
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
