"""Exact length-tolerance design for independently bounded conductivities.

Nodes are (normalized temperature, normalized integrated A, normalized integrated B).
Public formula functions accept fractions or floats. Constructed nodes and audit
results use Fraction throughout. Physical length ratio is (K_A/K_B) * rho.
"""
from fractions import Fraction as F
import random

from exact_table import RationalTable

HALF = F(1, 2)
QUARTERS = tuple(F(i, 4) for i in range(5))
STRAIGHT = tuple((t, t, t) for t in (F(0), HALF, F(1)))


def parameters(alpha, beta):
    if not (0 <= alpha < 1 and 0 <= beta < 1):
        raise ValueError("Normalized amplitudes must belong to [0,1)")
    u = (1-alpha)/(1+beta)
    v = (1+alpha)/(1-beta)
    C = (1+v)/(1+u)
    H = min((1+v)/2, 2/(1+u))
    return u, v, C, H


def upper_ratio(alpha, beta, rho):
    """Best directed rectification at the given normalized length ratio."""
    if rho <= 0:
        raise ValueError("Length ratio must be positive")
    if rho < 1:
        return upper_ratio(beta, alpha, 1/rho)
    u, v, C, H = parameters(alpha, beta)
    x = (v+rho)/(u+rho)
    return min(x, C/x, H)


def right_window(alpha, beta, target):
    """Full right-hand interval on which the target > 1 is feasible."""
    u, v, C, H = parameters(alpha, beta)
    if not 1 < target <= H:
        raise ValueError("Use a target strictly above one and at most the branch maximum")
    return (target*v-C*u)/(C-target), (v-target*u)/(target-1)


def nominal_interval(window, delta):
    """Nominal normalized ratios meeting the target under independent errors.

    The lengths may each vary over [1-delta,1+delta] times their nominal
    values. None indicates that the tolerance and target are incompatible.
    """
    low, high = window
    if not 0 < low <= high or not 0 <= delta < 1:
        raise ValueError("Use a positive window and a relative tolerance in [0,1)")
    factor = (1+delta)/(1-delta)
    bounds = factor*low, high/factor
    return bounds if bounds[0] <= bounds[1] else None


def square_profile(alpha, beta):
    parameters(alpha, beta)
    nodes = []
    for t in QUARTERS:
        dist = min(t, abs(t-HALF), 1-t)
        nodes.append((t, t-alpha*dist, t+beta*dist))
    return tuple(nodes)


def interpolate(node1, node2, weight):
    return tuple(x + weight*(y-x) for x, y in zip(node1, node2))


def at_temperature(nodes, t):
    for left, right in zip(nodes, nodes[1:]):
        if left[0] <= t <= right[0]:
            return interpolate(left, right, (t-left[0])/(right[0]-left[0]))
    raise ValueError("Temperature outside the tabulated range")


def physical_transport(nodes, length_ratio, mass_a=F(1), mass_b=F(1)):
    """Solve unnormalized segment heat balance, fixing L_B=1.

    Interpolate the zero of the residual in its physical temperature bin;
    temperatures and fluxes are returned in the order p,q,J+,J-.
    """
    if min(length_ratio, mass_a, mass_b) <= 0:
        raise ValueError("Both material integrals and lengths must be positive")
    def residual(node, forward):
        _, a, b = node
        if forward:
            return mass_a*(1-a)/length_ratio - mass_b*b
        return mass_b*(1-b) - mass_a*a/length_ratio

    def interface(forward):
        for left, right in zip(nodes, nodes[1:]):
            low = residual(left, forward)
            high = residual(right, forward)
            if low >= 0 >= high:
                return interpolate(left, right, low/(low-high))
        raise ArithmeticError("Interface was not bracketed")

    p, _, bp = interface(True)
    q, _, bq = interface(False)
    return p, q, mass_b*bp, mass_b*(1-bq)


def secant_profile(nodes, left, right):
    """Replace both cumulative curves on the two disjoint swept intervals."""
    if left == right:
        return nodes
    if not (0 < left < right < 1 or 1 < left < right):
        raise ValueError("Endpoints must be on the same side of matching")
    p0, q0, jf0, jr0 = physical_transport(nodes, left)
    p1, q1, jf1, jr1 = physical_transport(nodes, right)
    if jf0*jr1 != jf1*jr0:
        raise ValueError("Endpoints must have equal directed ratios")
    spans = ((p1,p0), (q0,q1))
    retained = {t for t, _, _ in nodes if not any(a < t < b for a,b in spans)}
    retained.update((p0, p1, q0, q1))
    return tuple(at_temperature(nodes, t) for t in sorted(retained))


def optimal_constant(alpha, beta, left, right):
    """Return the best constant, one realizing design, and its branch window.

    (None, None) denotes all positive lengths for the constant-one design.
    Both the requested and the returned interval use the original orientation.
    """
    alpha, beta, left, right = map(F, (alpha, beta, left, right))
    parameters(alpha, beta)
    if not 0 < left <= right:
        raise ValueError("The target interval must be finite, positive, and ordered")
    if left <= 1 <= right or alpha == beta == 0:
        return F(1), STRAIGHT, (None, None)
    if right < 1:
        value, nodes, (low, high) = optimal_constant(beta, alpha, 1/right, 1/left)
        reflected = tuple((1-t, 1-b, 1-a) for t,a,b in reversed(nodes))
        return value, reflected, (1/high, 1/low)
    value = min(upper_ratio(alpha,beta,left), upper_ratio(alpha,beta,right))
    low, high = right_window(alpha,beta,value)
    return value, secant_profile(square_profile(alpha,beta),low,high), (low,high)


def mass_table(nodes):
    return RationalTable([y[1]-x[1] for x,y in zip(nodes,nodes[1:])],
                         [y[2]-x[2] for x,y in zip(nodes,nodes[1:])])


def check_material(nodes, alpha, beta):
    for t in (F(0), HALF, F(1)):
        assert at_temperature(nodes,t) == (t,t,t)
    for x,y in zip(nodes,nodes[1:]):
        width = y[0]-x[0]
        assert 1-alpha <= (y[1]-x[1])/width <= 1+alpha
        assert 1-beta <= (y[2]-x[2])/width <= 1+beta


def representative_lengths(events):
    edges = sorted(set(events))
    return sorted({edges[0]/2, 2*edges[-1], *edges,
                   *((low+high)/2 for low,high in zip(edges,edges[1:]))})


def audit(seed=251126):
    rng = random.Random(seed)
    amplitudes = [(F(a, d), F(b, d)) for a,b,d in
                  [(0,0,5),(0,4,5),(4,0,5),(1,3,5),(3,1,5),(3,1,4),
                   (1,1,2),(9,1,10),(1,9,10),(99,97,100)]]
    amplitudes.extend((F(rng.randrange(18),19),F(rng.randrange(18),19)) for _ in range(12))
    intervals = ((F(1,7),F(4,5)), (F(2,5),F(2,5)), (F(4,5),F(7,5)),
                 (F(1),F(1)), (F(7,5),F(13,8)), (F(17,10),F(14,3)),
                 (F(5,2),F(5,2)), (F(9),F(11)))
    rows = []
    n_geometries = n_constant = n_physical = n_dominance = 0
    for alpha,beta in amplitudes:
        square = square_profile(alpha,beta)
        square_table = mass_table(square)
        peak_edges = sorted(((3+alpha)/(1+beta),(3-alpha)/(1-beta)))
        for low,high in (*intervals, tuple(peak_edges)):
            value, nodes, band = optimal_constant(alpha,beta,low,high)
            check_material(nodes,alpha,beta)
            tab = mass_table(nodes)
            endpoints = {low,high,F(1),*square_table.events(),*tab.events()}
            if band[0] is not None:
                assert band[0] <= low <= high <= band[1]
                endpoints.update(band)
                assert all(upper_ratio(alpha,beta,i)==value for i in band)
            predicted = F(1) if low <= 1 <= high else min(upper_ratio(alpha,beta,low),
                                                          upper_ratio(alpha,beta,high))
            assert value == predicted
            for rho in representative_lengths(endpoints):
                sq = square_table.at(rho)
                assert sq == upper_ratio(alpha,beta,rho)
                f = tab.at(rho)
                assert f <= sq
                n_geometries += 1
                if band[0] is None or band[0] <= rho <= band[1]:
                    assert f == value
                    n_constant += 1
                elif (rho-1)*(low-1) > 0:
                    assert f == sq < value
            for rho in set((low,high,(low+high)/2)):
                # Physical conductivities have different integrated strengths.
                p,q,jf,jr = physical_transport(nodes, rho*F(5,2), F(15,4),F(3,2))
                assert jf/jr == tab.at(rho) == value
                assert (p,q) == physical_transport(nodes,rho)[:2]
                n_physical += 1
            rows.append(dict(alpha=alpha,beta=beta,rho_lo=low,rho_hi=high,
                             best_constant=value,window_lo=band[0],window_hi=band[1]))
        def half_masses(amp):
            d = [F(rng.randrange(-50,51)) for _ in range(6)]
            centered = [v-sum(d)/len(d) for v in d]
            scale = max(F(1),*map(abs,centered))
            return [1+amp*v/scale for v in centered]
        sample = RationalTable(half_masses(alpha)+half_masses(alpha),
                               half_masses(beta)+half_masses(beta))
        for rho in representative_lengths(sample.events()+square_table.events()):
            assert sample.at(rho) <= upper_ratio(alpha,beta,rho)
            n_dominance += 1
    alpha,beta,target = F(1,5),F(3,5),F(5,4)
    low,high = right_window(alpha,beta,target)
    assert (low,high) == (F(29,17), F(19,2))
    value,nodes,band = optimal_constant(alpha,beta,low,high)
    assert value == target and band == (low,high)
    assert right_window(alpha,beta,F(4,3)) == (F(2),F(7))
    assert upper_ratio(alpha,beta,F(1,3)) == F(3,2)
    nominal = nominal_interval(band,F(2,5))
    assert nominal == (F(203,51),F(57,14)) and nominal[0] < 4 < nominal[1]
    assert nominal_interval(band,F(41,100)) is None
    for fa in (F(3,5),F(7,5)):
        for fb in (F(3,5),F(7,5)):
            assert mass_table(nodes).at(4*fa/fb) == target
    old_band = (F(27,10),F(57,17))
    assert nominal_interval(old_band,F(1,19))[0] == 3
    assert nominal_interval(old_band,F(54,1000)) is not None
    assert nominal_interval(old_band,F(55,1000)) is None
    checks = dict(seed=seed,amplitude_entries=len(amplitudes),distinct_amplitude_pairs=len(set(amplitudes)),
                  interval_designs=len(rows),event_and_interior_ratios=n_geometries,
                  constant_ratios=n_constant,physical_balance_checks=n_physical,
                  independent_material_comparisons=n_dominance)
    return checks,rows,nodes


if __name__ == "__main__":
    stats,_,example = audit()
    print(stats)
    for node in example:
        print(*node)
