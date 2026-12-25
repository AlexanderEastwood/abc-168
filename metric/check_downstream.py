"""Finite projection and convolution checks, plus numerical reference ladders."""

from itertools import product
from math import cos, pi, sin, sqrt

# Scale the two Gram projections by 64 to check all cells exactly.
m = 64
labels = list(product(range(8), repeat=2))
P = [[(8 * (i == k) - 1) * (8 * (j == l) - 1) for k, l in labels] for i, j in labels]
Q = [[m * (i == j) - P[i][j] for j in range(m)] for i in range(m)]
for i, j in product(range(m), repeat=2):
    assert P[i][j] == P[j][i]
    if i == j:
        assert (P[i][i], Q[i][i]) == (49, 15)
    assert sum(P[i][k] * P[k][j] for k in range(m)) == m * P[i][j]
    assert sum(P[i][k] * Q[k][j] for k in range(m)) == 0
    assert sum(Q[i][k] * Q[k][j] for k in range(m)) == m * Q[i][j]
print("Complementary Gram projections, ranks 49 and 15, all 4096 entries checked")


# Convolution of any nonzero signed sequence by a nonzero nonnegative one.
def convolve(u, v):
    out = [0] * (len(u) + len(v) - 1)
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            out[i + j] += x * y
    return out


def first(u):
    return next(i for i, x in enumerate(u) if x)


count = 0
for u in product((-1, 0, 1), repeat=5):
    if not any(u):
        continue
    for r in product((0, 1, 2), repeat=5):
        if any(r):
            assert first(convolve(u, r)) == first(u) + first(r)
            count += 1
print("Smallest nonzero coefficient checked on", count, "convolutions")


def close(x, y):
    assert abs(x - y) < 1e-12, (x, y)


a, b = 49 / 64, 15 / 64
for n in range(1, 101):
    angle = pi / (n + 1)
    z = [0] + [sqrt(2 / (n + 1)) * sin(j * angle) for j in range(1, n + 1)] + [0]
    close(sum(x * x for x in z), 1)
    for j in range(1, n + 1):
        close((z[j - 1] + z[j + 1]) / 2, z[j] * cos(angle))
    success = sum((a * x + b * y) ** 2 for x, y in zip(z, z[1:]))
    error = 2 * a * b * (1 - cos(angle))
    close(1 - success, error)
    if n in [1, 2, 4, 8, 16, 32, 64]:
        print("Reference levels %2d, optimal error %.8f" % (n, error))
    # At 7/9 and 2/9 the minimizing arcs put the mixed sector at the
    # first energy and both marginals at the second. The empty sector
    # follows the initial energy distribution.
    r = [x * x for x in z[1:-1]]
    empty = convolve([7 / 9, 2 / 9], r)
    marginal = convolve([0, 1], r)
    mixed = convolve([1, 0], r)
    for eps in (0, 1 / 64, 1 / 4, 1 / 2, 7 / 8, 31 / 32):
        u = sqrt(1 - eps) + sqrt(63 * eps)
        v = sqrt(1 - eps) - sqrt(eps / 63)

        def score(c, d, e):
            return sum(
                ((u * sqrt(x) + 14 * v * sqrt(y) + 49 * v * sqrt(w)) / 64) ** 2
                for x, y, w in zip(c, d, e)
            )

        close(score(empty, empty, empty), 1 - eps)
        assert score(empty, marginal, mixed) < 1 - eps
print("Sine ladders and noisy success comparisons passed for N=1 through 100")

assert 2 * a * b * (1 - cos(pi / 13)) > 0.01 > 2 * a * b * (1 - cos(pi / 14))
print("First occupied reference count with error below one percent: 13")
