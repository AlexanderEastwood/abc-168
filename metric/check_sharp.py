"""Finite checks for the cap example and the rotation smoothing estimates."""

from fractions import Fraction as Q
from math import comb, cos, isclose, pi, sin, sqrt
from random import Random


def integrate(poly, top):
    return sum(a * top**(i+1) / (i+1) for i, a in enumerate(poly))


def times(p, q):
    product = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            product[i+j] += a*b
    return product


def cap_moments():
    # s = 1 - x_1. All integrations are exact in the monomial basis.
    density = [Q(0), Q(3, 2), Q(-3, 4)]
    assert integrate(density, Q(2)) == 1
    for i in range(1, 101):
        w = Q(i, 100)
        move = [w / 2, Q(-1, 2)]
        mu = integrate(density, w)
        J = integrate(times(density, move), w)
        loss = times(move, [4 - move[0], -4 - move[1]])
        M = 2 * integrate(times(density, loss), w)
        assert mu == (3*w**2-w**3) / 4
        assert J == w**3 / 8 - w**4 / 32
        assert M == w**3 - 13*w**4 / 16 + 13*w**5 / 80
        assert 0 < M <= 8*J
        if w == Q(1, 10):
            assert w / 2 == Q(1, 20)
            assert 3*J == Q("0.000365625")
    print("100 cap heights: exact mass, displacement and antipodal loss integrals.")
    print("Height 0.1: distance error 0.05, mean triple shortfall at most 0.000365625.")


def random_unit(rng):
    v = [rng.gauss(0, 1) for _ in range(5)]
    length = sqrt(sum(t*t for t in v))
    return [t / length for t in v]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def dist(x, y):
    return sqrt(sum((a-b)**2 for a, b in zip(x, y)))


def deform(x, v, w):
    h = max(0.0, dot(x, v)-1+w) / 2
    return [a-h*b for a, b in zip(x, v)]


def finite_tests():
    rng = Random(3409)
    budgets = [1, 5, 9, 25, 64, 100, 256, 625]
    for n in budgets:
        points = [random_unit(rng) for _ in range(3*n)]
        w = 1 / (2*sqrt(n))
        assert 3*n*(3*w*w-w**3)/4 <= 9/16
        # Search for a cap missed by all readers of these sample triples.
        for _ in range(100):
            v = random_unit(rng)
            if all(dot(x, v) < 1-w for x in points):
                break
        else:
            raise AssertionError("No missed cap in the trial orientations")
        assert all(deform(x, v, w) == x for x in points)
        neg = [-t for t in v]
        B = 2-dist(deform(v, v, w), deform(neg, v, w))
        assert isclose(B, 1/(4*sqrt(n)), abs_tol=1e-12)
    print("8 sample budgets up to 625 triples: unchanged vertices and claimed polar errors.")


def kernel():
    for m in range(1, 41):
        N = 50*(m-1)
        D = comb(N+4, 4) + comb(N+3, 4)
        assert 12*D <= (50*m)**4
        for j in range(1, 101):
            t = j*pi/100
            a = (sin(m*t/2) / (m*sin(t/2)))**2
            # Cosine expansion of the degree m-1 normalized squared ratio.
            b = (m+2*sum((m-i)*cos(i*t) for i in range(1, m))) / m**2
            assert abs(a-b) < 1e-12
            assert abs(a**50 - b**50) < 1e-11
    tail = Q(5000, 20**3)**25 / (1-Q(1, 2**75))
    assert tail < Q(1, 2)
    assert sqrt(3)*(1+sqrt(2))*(0.5+3/sqrt(32)) < 4.5
    assert 9+pi*sqrt(2)*3/sqrt(32) < 12
    assert 96*pi < 24**2
    assert 40*pi < 126 and 24*sqrt(2*50**4/12) < 24500
    assert 1512 + Q(24500, 36) < 2200
    print("4000 kernel samples and 40 dimension bounds, plus tail and norm constants.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    cap_moments()
    finite_tests()
    kernel()
