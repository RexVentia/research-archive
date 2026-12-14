"""Exact verification of the first-mismatch filtration and shortest commutator."""
from math import comb


def first_mismatch(word, size):
    first = word & 1
    return next((j for j in range(1, size) if ((word >> j) & 1) != first), size)


def apply_twice_h(vec, size):
    out = [0] * len(vec)
    for word, value in enumerate(vec):
        if not value:
            continue
        out[word] += 2 * (word & 1) * value
        for bond in range(size - 1):
            if ((word >> bond) ^ (word >> (bond + 1))) & 1:
                other = word ^ (3 << bond)
                out[word] += value
                out[other] -= value
    return out


def proof_check(k):
    size = k + 2
    count = 1 << size
    grade = [first_mismatch(w, size) for w in range(count)]
    for w in range(count):
        descending = []
        for j in range(size - 1):
            if ((w >> j) ^ (w >> (j + 1))) & 1:
                new = w ^ (3 << j)
                assert abs(grade[w] - grade[new]) <= 1
                if grade[new] < grade[w]:
                    descending.append(new)
        if 2 <= grade[w] < size:
            assert descending == [w ^ (3 << (grade[w] - 1))]
        else:
            assert not descending

    for word in (w for w in range(count) if grade[w] > k):
        v = [int(w == word) for w in range(count)]
        answer = [0] * count
        for j in range(k + 1):
            piece = [value if g == 1 else 0 for g, value in zip(grade, v)]
            for _ in range(k - j):
                piece = apply_twice_h(piece, size)
            sign = (-1) ** j * comb(k, j)
            answer = [a + sign * b for a, b in zip(answer, piece)]
            if j < k:
                v = apply_twice_h(v, size)
        expected = [0] * count
        if grade[word] == k + 1:
            # k swaps bring the rightmost mismatch all the way to the second site.
            expected[word ^ (1 << (k + 1)) ^ 2] = 1
        assert answer == expected
    return count


if __name__ == '__main__':
    total = sum(proof_check(k) for k in range(1, 11))
    print(f'Verified all {total} configurations for grades, k=1,...,10; '
          'and 40 full shortest-path commutator columns with integer arithmetic.')
