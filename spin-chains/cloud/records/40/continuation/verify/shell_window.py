"""Certify the shell mean at 267/2 and throughout its closed 1/128 half-window."""
import sys
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from mpmath import iv

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder.parent))
import shell_evidence as shell
from block_tensor import chain, local_vectors, nn
from decide import ceilD, entropy, sqrtb

first, last = 18, 28
count = last - first + 1
center = F(267, 2)


@cache
def current_bound(p):
    file = folder.parent / 'inputs' / f'prefix_{p}_267.npz'
    if not file.exists():
        file = folder.parents[1] / 'old/new25-precision' / f'prefix_{p}_267.npz'
    tensors = chain(file, last + 1)
    states = [shell.vertex(tuple(map(nn, v))) for v in local_vectors(tensors, first)]
    zero = (nn(0),) * 3
    gradients = [zero] + [state[2] for state in states] + [zero]
    squared = sum(sum((x-y)**2 for x, y in zip(a, b)) for a, b in zip(gradients, gradients[1:]))
    # Physical p equals p/4 in the archive.  Sum |J_i|^2 <= 4*p_phys.
    speed = 2 * iv.sqrt(nn(F(p, 4)) * squared) / count
    return speed, sum(state[1] for state in states) / count


@cache
def halfline_pad(t, p):
    end = F((t * 32).__ceil__(), 32)
    bounds = [min(shell.cf.volume(114, j, end, p, b=b) for b in (6, 7, 8))
              for j in range(first, last + 1)]
    assert max(bounds) < F(1, 2)
    return sum((2 * entropy(ceilD(v))[1] for v in bounds), F(0)) / count


def joint(halfwidth, p):
    upper, _, _, _, radius = shell.exact_block(p, first, last)
    speed, mean_k = current_bound(p)
    sigma = nn(sqrtb(F(p, 4) * (1-F(p, 4)))[1])
    h = nn(halfwidth)
    upper += h * speed + nn(halfline_pad(center+halfwidth, p) - halfline_pad(center, p))
    if p == 2:
        a = radius + nn('0.00003')
        upper += 2 * mean_k * (2 * a * sigma * h + (sigma * h)**2)
    return upper


def mean(halfwidth):
    core = sum(joint(halfwidth, p) for p in (2, 1))
    outer = sum(F(shell.proof(center, j, halfwidth, 210)[4]) for j in range(29, 36))
    return (count * core + nn(outer)) / 18


if __name__ == '__main__':
    print('current A,B', *[shell.upper_text(current_bound(p)[0]) for p in (2, 1)], flush=True)
    for h, threshold in ((F(0), F('-0.0071179340')), (F(1, 128), F('-0.0003588209'))):
        value = mean(h)
        assert value < nn(threshold)
        print(str(h), shell.upper_text(value), flush=True)
