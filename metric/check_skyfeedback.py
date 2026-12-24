"""Exact real Jacobians, singular fibers and adaptive choice tests."""
from fractions import Fraction as F
from itertools import combinations, product


def mul(p, q):
    x, y = p
    u, v = q
    return x*u-y*v, x*v+y*u


def add(p, q):
    return p[0]+q[0], p[1]+q[1]


def poly(roots, m=4):
    a = [(1, 0)]
    for x, y in roots:
        a = [add(p, mul((-x, -y), q))
             for p, q in zip([(0, 0)]+a, a+[(0, 0)])]
    return a+[(0, 0)]*(m+1-len(a))


def evals(a, z):
    b = (0, 0)
    for v in reversed(a):
        b = add(mul(b, z), v)
    return b


def intensity(a, z):
    x, y = evals(a, z)
    return x*x+y*y


def derivative(a, z):
    # Real coordinates ordered by coefficient then real/imaginary.
    # Omit the common two and the positive spinor normalization factor.
    x, y = evals(a, z)
    b = (x, -y)
    row = []
    for _ in a:
        row.extend((b[0], -b[1]))
        b = mul(b, z)
    return row


def rank(rows):
    pivots = {}
    for v in rows:
        for i in range(len(v)):
            x = v[i]
            if not x:
                continue
            if i not in pivots:
                pivots[i] = [F(y, x) for y in v]
                break
            v = [y-x*z for y, z in zip(v, pivots[i])]
    return len(pivots)


def menus():
    first = [(t, 0) for t in range(-4, 5)]
    # Rational test slopes 13t. Universal existence uses the proof.
    second = [(5*t, 12*t) for t in range(1, 10)]
    for k in range(5):
        roots = [(i-2, 0) for i in range(k)]
        family = [poly(roots+[(j+1, (j+2)*sign) for j, sign in enumerate(signs)])
                  for signs in product((-1, 1), repeat=4-k)]
        assert len({tuple(intensity(a, z) for z in first) for a in family}) == 1
        assert len(family) == 2**(4-k)
        assert all(rank([derivative(a, z) for z in first]) == 9-k for a in family)
        for z in second:
            if len({intensity(a, z) for a in family}) == len(family):
                break
        else:
            raise AssertionError("No separator in the test menu")
        for menu in combinations(second, 4):
            if z in menu and all(rank([derivative(a, u) for u in first+list(menu)]) == 9
                                 for a in family):
                break
        else:
            raise AssertionError("No common rank completion")
        print(f"{len(family)} candidates, rank {9-k} -> 9, "
              f"test choices {[u[0]//5 for u in menu]}")
    # A conjugate pair and a double root at infinity.
    q = poly([(2, 1), (2, -1)])
    assert rank([derivative(q, z) for z in first]) == 5
    assert rank([derivative(q, z) for z in first+second]) == 9


def obstruction():
    # Four dark first queries and eight further intensities leave an
    # imaginary direction invisible to first order. Use reflection symmetry:
    # all later points are purely imaginary, P and the constant are even.
    a = poly([(-2, 0), (-1, 0), (1, 0), (2, 0)])
    points = [(t, 0) for t in (-2, -1, 1, 2)]+[(0, t) for t in range(1, 9)]
    assert not any(intensity(a, z) for z in points[:4])
    for e in range(1, 7):
        delta = F(1, 2**e)
        b = a[:]
        b[0] = add(b[0], (0, delta))
        assert all(intensity(b, z)-intensity(a, z) == delta**2 for z in points)
    print("72 exact quadratic changes with no first-order change")


if __name__ == '__main__':
    menus()
    obstruction()
