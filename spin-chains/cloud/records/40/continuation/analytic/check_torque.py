"""Independent spin-basis checks for the collective row and cutoff estimates."""
from itertools import combinations
from math import sqrt

import numpy as np
from scipy.linalg import eigh


def sector(length, charge):
    return [sum(1 << site for site in occupied) for occupied in combinations(range(length), charge)]


def hamiltonian(length, states):
    index = {state: position for position, state in enumerate(states)}
    matrix = np.zeros((len(states), len(states)))
    for position, state in enumerate(states):
        matrix[position, position] = state & 1
        for j in range(length - 1):
            if ((state >> j) ^ (state >> (j + 1))) & 1:
                exchanged = state ^ (3 << j)
                matrix[position, position] += 0.5
                matrix[index[exchanged], position] -= 0.5
    return matrix


def lowering(states, lower_states, site):
    index = {state: position for position, state in enumerate(lower_states)}
    matrix = np.zeros((len(lower_states), len(states)))
    for position, state in enumerate(states):
        if state & (1 << site):
            matrix[index[state ^ (1 << site)], position] = 1
    return matrix


def evolve(energies, vectors, state, time):
    return vectors @ (np.exp(-1j * energies * time) * (vectors.T @ state))


def check(length, charge):
    initial_states = sector(length, charge)
    lowered_states = sector(length, charge - 1)
    k = hamiltonian(length, initial_states)
    k_lower = hamiltonian(length, lowered_states)
    energies, vectors = eigh(k)
    lower_energies, lower_vectors = eigh(k_lower)
    lowering_sites = [lowering(initial_states, lowered_states, j) for j in range(length)]
    collective_spin = sum(lowering_sites)
    p = charge / length
    b = sqrt(charge * (length - charge + 1))
    dicke = np.ones(len(initial_states)) / sqrt(len(initial_states))
    lower_dicke = np.ones(len(lowered_states)) / sqrt(len(lowered_states))
    assert np.max(abs(k_lower @ collective_spin - collective_spin @ k + lowering_sites[0])) < 5e-15
    assert np.max(abs(collective_spin @ dicke - b * lower_dicke)) < 5e-15
    assert abs(np.vdot(dicke, k @ dicke) - p) < 5e-15

    measured = max_row_residual = current_ratio = 0.0
    for time in [0.0, 0.71, 2.5, 7.0, 26.0, 100.0, 300.0]:
        state = evolve(energies, vectors, dicke, time)
        adjacent_state = evolve(lower_energies, lower_vectors, lower_dicke, time)
        diff = collective_spin @ state - b * adjacent_state
        direct_integral = evolve(lower_energies, lower_vectors, collective_spin @ state, -time) - b * lower_dicke
        # Independent energy-basis integral of -i tau_u(s_0^-), including coincident eigenvalues.
        initial_amplitudes = vectors.T @ dicke
        boundary_matrix = lower_vectors.T @ lowering_sites[0] @ vectors
        gaps = lower_energies[:, None] - energies[None, :]
        integrated_phase = -1j * time * np.exp(0.5j * gaps * time) * np.sinc(gaps * time / (2 * np.pi))
        direct_ward = lower_vectors @ ((integrated_phase * boundary_matrix) @ initial_amplitudes)
        assert np.linalg.norm(direct_ward - direct_integral) < 5e-12
        for site_lower in lowering_sites:
            row = np.vdot(site_lower @ state, collective_spin @ state) / b
            adjacent = np.vdot(site_lower @ state, adjacent_state)
            error = row - adjacent
            assert abs(error) <= np.linalg.norm(diff) / b + 1e-13
            corr_integral = np.vdot(site_lower @ state, evolve(lower_energies, lower_vectors, direct_ward, time)) / b
            max_row_residual = max(max_row_residual, abs(corr_integral - error))
            measured = max(measured, abs(error))
        assert np.linalg.norm(diff) <= time + 5e-13
        for L in range(1, length):
            localized_sum = sum(max(1 - j / L, 0) * term for j, term in enumerate(lowering_sites))
            current = k_lower @ localized_sum - localized_sum @ k + lowering_sites[0]
            current_bound = 1 / (sqrt(2) * L) + sqrt(2 * p / L)
            current_ratio = max(current_ratio, np.linalg.norm(current @ state) / current_bound)
            assert np.linalg.norm(diff) <= L + 1 + time * current_bound + 1e-12

    for d in range(length):
        site_projection = np.diag([(bits >> d) & 1 for bits in initial_states])
        assert np.linalg.eigvalsh((2 * d + 1) * k - site_projection)[0] > -1e-10
    one_states = sector(length, 1)
    k_one = hamiltonian(length, one_states)
    for d in range(length):
        saturated = np.array([2 * min(bits.bit_length() - 1, d) + 1 for bits in one_states])
        assert (2 * d + 1) * (saturated @ k_one @ saturated) == (2 * d + 1)**2

    ratio_spectral = 0.0
    energy_transfer = lower_vectors.T @ lowering_sites[0] @ vectors
    for width in [0.01, 0.1, 0.3, 0.7]:
        for bottom in np.linspace(0, max(energies[-1], lower_energies[-1]), 151):
            upper = bottom + width
            lower_mask = (lower_energies >= bottom - 1e-13) & (lower_energies <= upper + 1e-13)
            mask = (energies >= bottom - 1e-13) & (energies <= upper + 1e-13)
            if np.any(lower_mask) and np.any(mask):
                block = energy_transfer[np.ix_(lower_mask, mask)]
                best = min(
                    min((L + 1) * width / 2,
                        sqrt(upper) * width * sum((1 - j / L) * sqrt(2 * j + 1) for j in range(L)))
                    + sqrt(2 * upper / L)
                    for L in range(1, length)
                )
                ratio_spectral = max(ratio_spectral, np.linalg.norm(block, 2) / best)
    assert max_row_residual < 5e-12
    assert max(current_ratio, ratio_spectral) < 1 + 1e-12
    return [length, charge, f'{max_row_residual:.4g}', f'{measured:.7f}', f'{current_ratio:.7f}', f'{ratio_spectral:.7f}']


if __name__ == '__main__':
    print('length,charge,ward_row_residual,max_sampled_row_error,max_current_bound_ratio,max_spectral_bound_ratio')
    for config in [(8, 2), (8, 4), (12, 3)]:
        print(','.join(map(str, check(*config))))
