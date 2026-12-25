"""Two resonant columns in a covariant, data-preserving measurement."""

from fractions import Fraction as F
from math import acos, cos, fsum, pi, sin, sqrt


def exact_checks():
    p, q = F(49, 64), F(15, 64)
    assert p + q == 1 and p > q
    assert 64 * p == 49 and 64 * q == 1 + 7 + 7
    # In the first occupied block only the mixed sector can carry 49
    # units. A block carrying mixed cannot carry either 7 at cap 50.
    assert 49 > 1 + 7 + 7 and 1 + 49 + 7 > 50
    assert 64 * q < 49
    assert F(1, 2) - F(1, 4) > 0
    # Compressed density is positive definite on the resonant pair.
    assert p * q / 4 > p * q / 16
    assert p * q / 16 > F(1, 12) ** 2
    # a-b = asin(1/sqrt(15)) > 1/4 and a+b > 3/2.
    assert F(1, 15) > F(1, 4) ** 2
    h = F(1, 32)
    assert h == F(1, 4) * F(3, 2) * F(1, 12)
    # A stronger bound gives a strictly positive rational saving.
    assert p * q / 16 > F(1, 10) ** 2
    saving = h * (F(1, 4) * F(3, 2) * F(1, 10) - h) / 6
    assert saving > 0
    print("Guaranteed strict saving exceeds", saving)


def dot(x, y):
    return fsum(a * b for a, b in zip(x, y))


def illustration():
    p, q = 49 / 64, 15 / 64
    a, b = pi / 2, acos(1 / sqrt(15))
    c, h = sqrt(p * q) / 4, 1 / 32
    old = p * a**2 + q * b**2

    def change(t):
        phi, speed = h * t * (1 - t), h * (1 - 2 * t)
        u = (cos(a * t), sin(a * t), 0, 0)
        v = (0, 0, cos(b * t), sin(b * t))
        du = (-a * sin(a * t), a * cos(a * t), 0, 0)
        dv = (0, 0, -b * sin(b * t), b * cos(b * t))
        C, S = cos(phi), sin(phi)
        x = [C * i + S * j for i, j in zip(u, v)]
        y = [-S * i + C * j for i, j in zip(u, v)]
        dx = [C * i + S * j + speed * k for i, j, k in zip(du, dv, y)]
        dy = [-S * i + C * j - speed * k for i, j, k in zip(du, dv, x)]
        assert abs(dot(x, y)) < 1e-14
        assert abs(dot(x, x) - 1) + abs(dot(y, y) - 1) < 1e-14
        if t in (0, 1):
            assert tuple(x) == u and tuple(y) == v
        new_pair = p * dot(dx, dx) / 2 + q * dot(dy, dy) / 2 + 2 * c * dot(dx, dy)
        delta = new_pair - old / 2
        formula = (a * a - b * b) * ((q - p) * S * S / 2 - 2 * c * S * C) + speed**2 / 2
        assert abs(delta - formula) < 1e-14
        return delta

    n = 2048
    delta = fsum(
        change(i / n) * (1 if i in (0, n) else 4 if i % 2 else 2) for i in range(n + 1)
    ) / (3 * n)
    assert delta < h * (h - (a * a - b * b) * c) / 6 < 0
    print("Independent rotation cost %.9f" % old)
    print("Coherent path cost %.9f (numerical quadrature)" % (old + delta))


if __name__ == "__main__":
    exact_checks()
    illustration()


def coherent_exchange_check():
    from math import acos, sqrt, sin, cos, fsum

    def derivative(t):
        return -acos(sqrt(t)) / sqrt(t * (1 - t))

    def objective_derivative(x):
        return (derivative(x / 49) - 36 / 35 * derivative((1 - 36 * x / 35) / 15)) / 64

    # The two identical doublets live in independent subspaces. Each has
    # the same two amplitudes across its sector pair as the original example.
    assert sorted(g + e for g in (0, 2) for e in (0, 1)) == [0, 1, 2, 3]
    assert sorted(g + e for g in (1, 3) for e in (0, 1)) == [1, 2, 3, 4]
    for g in range(4):
        partner = g ^ 2
        assert abs(g - partner) == 2
        for e in (0, 1):
            assert partner + (g - partner + e) == g + e
    p, q = 49 / 64, 15 / 64
    c = sqrt(p * q) / 8
    low, high = 0, 35 / 36
    for _ in range(48):
        x = (low + high) / 2
        if objective_derivative(x) > 0:
            high = x
        else:
            low = x
    x = (low + high) / 2
    a = acos(sqrt(x / 49))
    b = acos(sqrt((1 - 36 * x / 35) / 15))
    h = (a * a - b * b) * c
    assert 0 < h < 1

    def change(t):
        phi = h * t * (1 - t)
        return (a * a - b * b) * (
            (q - p) / 4 * sin(phi) ** 2 - 2 * c * sin(phi) * cos(phi)
        ) + h * h * (1 - 2 * t) ** 2 / 4

    n = 1024
    delta = fsum(change((i + 0.5) / n) for i in range(n)) / n
    assert delta < -h * h / 12
    print("Two-doublet exchange cost change (numerical) %.10f" % delta)


if __name__ == "__main__":
    coherent_exchange_check()
