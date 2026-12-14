"""Material models and global length optimization for a two-segment thermal diode."""
from dataclasses import dataclass
from functools import lru_cache
from heapq import heappop, heappush
from itertools import count
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator, make_interp_spline
from scipy.optimize import brentq, minimize_scalar


@dataclass
class Pair:
    cold: float
    hot: float
    k_a: object
    k_b: object
    int_a: object
    int_b: object

    def __post_init__(self):
        self.total_a = float(self.int_a(self.hot))
        self.total_b = float(self.int_b(self.hot))
        self.r0 = self.total_a / self.total_b

    def norm(self, temp):
        return self.int_a(temp) / self.total_a, self.int_b(temp) / self.total_b


@dataclass(frozen=True)
class State:
    s: float
    p: float
    q: float
    af: float
    bf: float
    ar: float
    br: float

    @property
    def ratio(self):
        return (1 + self.bf - self.af) / (1 - self.br + self.ar)


def state(pair, s):
    """s = r/(r+r0); the compact endpoints represent single-material limits."""
    if not 0 <= s <= 1:
        raise ValueError("s must lie in [0,1]")
    if s == 0:
        return State(s, pair.hot, pair.cold, 1., 1., 0., 0.)
    if s == 1:
        return State(s, pair.cold, pair.hot, 0., 0., 1., 1.)

    def mix(t):
        a, b = pair.norm(t)
        return (1 - s) * a + s * b

    def invert(target):
        return brentq(lambda t: mix(t) - target, pair.cold, pair.hot,
                      xtol=2e-13, rtol=1e-14)

    p = invert(1 - s)
    q = p if s == 0.5 else invert(s)
    return State(s, p, q, *pair.norm(p), *pair.norm(q))


def by_length(pair, r):
    if not np.isfinite(r) or r <= 0:
        raise ValueError("r must be positive and finite")
    return state(pair, r / (pair.r0 + r))


def interval_upper(left, right, matched):
    """Upper bounds valid for every interior s, using monotone interface motion."""
    bounds = [1 + matched]
    # The forward interface moves down the temperature axis, the reverse moves up.
    for num, den in [(1 + left.bf - right.af, 1 - right.br + left.ar),
                     (left.bf, 1 - right.br), (1 - right.af, left.ar)]:
        if den > 1e-13:
            bounds.append(num / den)
    # Ordinary double precision, not an interval-arithmetic proof.
    return min(bounds) + 3e-11


def global_optimum(pair, tol=2e-5):
    """Bound the optimal VALUE over the full positive length axis.

    Initial local searches only improve the feasible lower bound. Every
    s-interval participates in the independent upper-bound calculation.
    """
    if tol < 1e-9:
        raise ValueError("Requested tolerance is below the intended floating-point range")
    evaluate = lru_cache(maxsize=None)(lambda v: state(pair, v))
    nodes = list(np.linspace(0, 1, 33))
    samples = [evaluate(s) for s in nodes]
    best = max(samples, key=lambda z: z.ratio)
    for prev, here, following in zip(samples, samples[1:], samples[2:]):
        if here.ratio > prev.ratio and here.ratio >= following.ratio:
            res = minimize_scalar(lambda u: -evaluate(u).ratio,
                                  bounds=(prev.s, following.s), method="bounded",
                                  options={"xatol": 2e-13})
            trial = evaluate(res.x)
            if trial.ratio > best.ratio:
                best = trial
    matched = evaluate(0.5).ratio
    heap, order = [], count()

    def add(left, right):
        upper = interval_upper(left, right, matched)
        if upper >= best.ratio:
            heappush(heap, (-upper, next(order), left, right))

    for left, right in zip(samples, samples[1:]):
        add(left, right)
    splits = 0
    while heap and -heap[0][0] > best.ratio + tol:
        _, _, left, right = heappop(heap)
        middle = evaluate((left.s + right.s) / 2)
        if middle.ratio > best.ratio:
            best = middle
        add(left, middle)
        add(middle, right)
        splits += 1
        if splits > 200000:
            raise RuntimeError("Refinement budget exhausted")
    upper = max(best.ratio, -heap[0][0] if heap else best.ratio)
    return best, upper, splits, evaluate.cache_info().misses


C = np.pi / 10
NODES, WEIGHTS = np.polynomial.legendre.leggauss(64)


def plateau_heights(r_min, r_max):
    if not (1 < r_min <= r_max and np.isfinite(r_max)):
        raise ValueError("Use a finite, ordered length interval strictly above 1")
    eta = max(abs(3 - r) / (1 + r) for r in (r_min, r_max))
    numerator = C * (1 - eta) / 4
    return numerator / (1 + C * eta), numerator / (1 - C * eta)


def plateau_height(r_min, r_max):
    """Height used on both halves in the equal-height design."""
    return plateau_heights(r_min, r_max)[0]


def profile_pair(kind, beta=8, r_min=2.7, r_max=3.3):
    """All profiles have equal half-interval integrals and identical k extrema."""
    if kind not in {"sine", "cubic", "tanh", "square", "flat", "optimal_flat"}:
        raise ValueError("Unknown profile")
    if beta <= 0:
        raise ValueError("beta must be positive")
    low_cap, high_cap = plateau_heights(r_min, r_max)

    def cap(t):
        if kind == "flat":
            return low_cap
        return np.where(np.asarray(t) < 0.5, low_cap, high_cap)

    def distance(t):
        folded = np.remainder(t, 0.5)
        return np.minimum(folded, 0.5 - folded)

    def waveform(t):
        sine = np.sin(4 * np.pi * t)
        if kind == "sine":
            return sine
        if kind == "cubic":
            return (3 * sine - sine**3) / 2
        if kind == "tanh":
            return np.tanh(beta * sine) / np.tanh(beta)
        if kind in {"flat", "optimal_flat"}:
            return np.where(C * distance(t) < cap(t), np.sign(sine), 0.)
        return np.sign(sine)

    def h(t):
        z = distance(t)
        if kind == "sine":
            return C * (1 - np.cos(4 * np.pi * z)) / (4 * np.pi)
        if kind == "cubic":
            return C * (9 * (1 - np.cos(4 * np.pi * z))
                        + (1 - np.cos(12 * np.pi * z)) / 3) / (32 * np.pi)
        if kind == "tanh":
            # Gauss rule on [0,z]. Symmetry handles the other quarters.
            half = np.asarray(z)[..., None] / 2
            return C * z / 2 * (waveform(half * (1 + NODES)) @ WEIGHTS)
        if kind in {"flat", "optimal_flat"}:
            return np.minimum(C * z, cap(t))
        return C * z

    return Pair(0., 1., lambda t: 1 - 3 * C * waveform(t),
                lambda t: 1 + C * waveform(t), lambda t: t - 3 * h(t),
                lambda t: t + h(t))


def increasing_pair():
    """Second analytic check: both individual conductivities strictly increase."""
    def base(t):
        return (t + 3 * t**2) / 4

    def base_prime(t):
        return (1 + 6*t) / 4

    def delta(t):
        return t * (1 - t) * (t - 2/3)**2 / 2

    def delta_prime(t):
        return ((1 - 2*t) * (t - 2/3)**2 / 2 + t * (1 - t) * (t - 2/3))

    return Pair(0., 1., lambda t: base_prime(t) - delta_prime(t), base_prime,
                lambda t: base(t) - delta(t), base)


def copper_k(t):
    # NIST OFHC copper, RRR 300. Both polynomials use u = sqrt(T/K).
    u = np.sqrt(t)
    num = np.polynomial.polynomial.polyval(u, [1.357, 2.669, -0.6683, 0.05773, 0])
    den = np.polynomial.polynomial.polyval(u, [1, 0.3981, -0.1346, 0.01342, 0.0002147])
    return 10 ** (num / den)


def cu_si(method="pchip", cold=15., hot=275.):
    data = np.genfromtxt(Path(__file__).with_name("silicon.csv"), names=True, delimiter=",")
    t, k = data["temperature_K"], 100 * data["conductivity_W_per_cm_K"]
    if not (t[0] <= cold < hot <= t[-1]):
        raise ValueError("Baths must be inside both inputs' tabulated ranges")
    if method == "pchip":
        silicon = PchipInterpolator(t, k, extrapolate=False)
    elif method == "linear":
        silicon = make_interp_spline(t, k, k=1)
    else:
        raise ValueError("Unknown interpolation")
    prim = silicon.antiderivative()

    def cu_integral(temp):
        half = (np.asarray(temp) - cold) / 2
        return half * (copper_k(cold + half[..., None] * (1 + NODES)) @ WEIGHTS)

    return Pair(cold, hot, copper_k, silicon, cu_integral,
                lambda temp: prim(temp) - prim(cold))


def finite_volume(pair, r, cells, forward=True):
    """Independent spatial method: midpoint conductivities, Picard iteration.

    No cumulative conductivities or integral-method interface values are used.
    Both segments use 'cells' equal spatial cells; L_B is fixed to one.
    """
    left, right = (pair.hot, pair.cold) if forward else (pair.cold, pair.hot)
    widths = np.repeat([r / cells, 1 / cells], cells)
    position = np.r_[0., np.cumsum(widths)] / (r + 1)
    temps = left + (right - left) * position
    denom = pair.hot - pair.cold
    for _ in range(7000):
        mid = (temps[:-1] + temps[1:]) / 2
        k = np.r_[pair.k_a(mid[:cells]), pair.k_b(mid[cells:])]
        resistances = widths / k
        current = (left - right) / np.sum(resistances)
        proposal = np.r_[left, left - current * np.cumsum(resistances)]
        residual = np.max(abs(proposal - temps)) / denom
        if residual < 1e-12:
            return abs(float(current)), float(proposal[cells])
        temps += 0.35 * (proposal - temps)
    raise RuntimeError("Spatial iteration did not converge")
