"""Exact allocation and normalization checks, then numerical minimization."""

from fractions import Fraction as Q
from itertools import product
from math import acos, sqrt


def f(t):
    return acos(sqrt(t)) ** 2


def slope(t):
    return -acos(sqrt(t)) / sqrt(t * (1 - t))


def cost(x):
    return (49 * f(x / 49) + 15 * f((1 - 36 * x / 35) / 15)) / 64


def derivative(x):
    return (slope(x / 49) - 36 / 35 * slope((1 - 36 * x / 35) / 15)) / 64


def check():
    # Bits 1, 2, 3 indicate support on first, second or both energies.
    ranks = [7, 7, 49]
    feasible = []
    for masks in product((1, 2, 3), repeat=3):
        if all(
            1 + sum(d for d, m in zip(ranks, masks) if m & bit) <= 50 for bit in (1, 2)
        ):
            feasible.append(masks)
    assert feasible == [(1, 1, 2), (2, 2, 1)]
    print("Central nonconstant sector supports:", feasible)
    assert sorted(g + e for g in (0, 2) for e in (0, 1)) == [0, 1, 2, 3]
    for g, e in product((0, 2), (0, 1)):
        assert (2 - g) + (2 * g - 2 + e) == g + e
    for j in range(1001):
        x = Q(35 * j, 36000)
        s = x / 35
        u = x / (1 - s)
        y = 1 - 36 * x / 35
        assert 0 <= u <= 1
        assert (1 - s) * (49 + u) + 14 * s == 49
        assert (1 - s) * (15 - u) + 50 * s == 15
        assert (1 - s) * u == x and (1 - s) * (1 - u) == y
        assert x + y == 1 - s
    print("Exact block masses and squared overlap numerators:", 1001, "splits")
    a, b = 0.0, 35 / 36
    for _ in range(50):
        mid = (a + b) / 2
        if derivative(mid) < 0:
            a = mid
        else:
            b = mid
    assert derivative(a) < 0 < derivative(b)
    assert f(1 / 64) < cost(mid) < cost(3 / 4) < cost(0)
    print("Numerical minimizing x: %.8f" % mid)
    print("Free, exchange, unchanged: %.8f %.8f %.8f" % (f(1 / 64), cost(mid), cost(0)))


if __name__ == "__main__":
    check()
