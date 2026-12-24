"""Finite geometric checks for the exact mesh test. Python 3, standard library."""
from itertools import combinations, product
from math import acos, fsum, prod, sqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run without optimization.")

corners = list(product((0, 1), repeat=4))
tol = 3e-12


def insert(x, axis, value):
    return x[:axis] + (value,) + x[axis:]


def vertex(m, axis, sign, base, corner):
    # Cube coordinates in units of 1/m. All vertices have infinity norm m.
    row = tuple(2*(a+b)-m for a, b in zip(base, corner))
    return insert(row, axis, sign*m)


def dot(x, y):
    return fsum(a*b for a, b in zip(x, y))


def length(x):
    return sqrt(dot(x, x))


def unit(x):
    r = length(x)
    return tuple(a/r for a in x)


def diff2(x, y):
    return fsum((a-b)**2 for a, b in zip(x, y))


def negate(x):
    return tuple(-a for a in x)


def mesh():
    m = 4
    identifiers = {}
    pairs = set()
    axes = {insert((0,)*4, j, sign*m) for j in range(5) for sign in (-1, 1)}
    cells = 0
    for j, sign in product(range(5), (-1, 1)):
        for base in product(range(m), repeat=4):
            vertices = {vertex(m, j, sign, base, k) for k in corners}
            assert len(vertices) == 16
            sites = vertices | {negate(v) for v in vertices} | axes
            assert len(sites) <= 42 and all(negate(v) in sites for v in sites)
            ids = sorted(identifiers.setdefault(v, len(identifiers)) for v in sites)
            pairs.update(combinations(ids, 2))
            cells += 1
    assert cells == 10*m**4
    assert len(identifiers) == (m+1)**5-(m-1)**5
    assert len(pairs) <= 8610*m**4
    print("Grid m = 4:", cells, "cells,", len(identifiers), "directions,", len(pairs), "distinct queries.")

    # A genuine hidden cap on the gridded sphere. Check exact integer inequalities
    # against the cut 1-1/(8m^2) in the direction of a face midpoint.
    w = (m, 1, 0, 0, 0)
    q = 8*m*m
    for v in identifiers:
        z = sum(a*b for a, b in zip(v, w))
        assert (q*z)**2 < (q-1)**2 * (m*m+1) * sum(a*a for a in v)
    print("One cap misses the whole grid. Halving its slope hides a polar error of 1/" + str(2*q) + ".")


def interpolation():
    rng = Random(347)
    checks = 0
    for m in (4, 5, 8, 16, 64, 256):
        h = 4/m
        rho = 1-h*h/2
        for j, sign in product(range(5), (-1, 1)):
            for trial in range(10):
                base = tuple(rng.randrange(m) for _ in range(4))
                t = [rng.random() for _ in range(4)]
                if trial < 4:
                    t[trial] = 0.0  # Shared face
                if trial == 4:
                    t = [.5]*4
                v = [vertex(m, j, sign, base, k) for k in corners]
                y = insert(tuple(2*(a+b)-m for a, b in zip(base, t)), j, sign*m)
                x = unit(y)
                u = [unit(z) for z in v]
                weights = [prod(a if b else 1-a for a, b in zip(t, k)) for k in corners]
                total = fsum(w*length(z) for w, z in zip(weights, v))
                lam = [w*length(z)/total for w, z in zip(weights, v)]
                beta = length(y)/total
                b = [fsum(w*z[i] for w, z in zip(lam, u)) for i in range(5)]
                assert abs(fsum(lam)-1) < tol
                assert rho-tol <= beta <= 1+tol
                assert diff2(b, [beta*a for a in x]) < tol**2
                angles = [acos(min(1, max(-1, dot(x, z)))) for z in u]
                assert max(angles) <= h+tol
                variance = fsum(w*diff2(z, b) for w, z in zip(lam, u))
                bound = fsum(w*a*a for w, a in zip(lam, angles))-variance
                check = fsum(w*(a*a-diff2(x, z)) for w, a, z in zip(lam, angles, u))
                assert abs(bound-check-diff2(x, b)) < tol
                assert -tol <= bound <= h**4/3+tol
                checks += 1
    print("Barycentric, angular and variance inequalities:", checks, "numerical cases on all ten faces.")


if __name__ == "__main__":
    mesh()
    interpolation()
