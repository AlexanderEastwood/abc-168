"""Finite checks on a real future cone with priced prime labels."""
from fractions import Fraction as F
from itertools import product

branches = ((1, 0, 2, 1), (0, 1, 1, 2), (0, 1, -1, 2))


def move(g, s):
    a, b, c, d = g
    x, y, z = s
    return (a*a*x + 2*a*b*y + b*b*z,
            a*c*x + (a*d + b*c)*y + b*d*z,
            c*c*x + 2*c*d*y + d*d*z)


def det(s):
    x, y, z = s
    return x*z - y*y


def norm(s, p, n):
    for i in range(1, n+1):
        if any(x % p**i for x in s):
            return F(1, p**i)
    return F(0)


def plus(s, t):
    return tuple(x+y for x, y in zip(s, t))


def future(s, k, p, n):
    return s[0] >= 0 and s[2] >= 0 and det(s) >= norm(k, p, n)**2


for p, n in ((3, 3), (5, 2), (7, 2)):
    for k in product(range(p**n), repeat=3):
        d = norm(k, p, n)
        assert all(norm(move(g, k), p, n) == d for g in branches)
        if d:
            assert d >= F(1, p**n)
            assert not future((1, 1, 1), k, p, n)
            assert not future((d/2, 0, d/2), k, p, n)
            assert future((d, 0, d), k, p, n)
    print('modulus', p**n, 'labels', p**(3*n), 'minimum positive cost', F(1, p**n))

labels = tuple(product(range(3), repeat=3))
matrices = tuple(tuple(F(u, 3) for u in v) for v in product(range(-2, 3), repeat=3))
allowed = [(s, k) for s, k in product(matrices, labels) if future(s, k, 3, 1)]
for s, k in allowed:
    for g in branches:
        assert future(move(g, s), move(g, k), 3, 1)
    for t, l in allowed:
        assert future(plus(s, t), plus(k, l), 3, 1)
print('modulus 3, checked ordered sums', len(allowed)**2)
