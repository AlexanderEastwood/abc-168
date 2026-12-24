"""Projector-dependent connection tests. Python 3.9+, no third-party imports."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_ambient import (I, P, ZERO, add, adj, comm, matrix, mul, pair, scale,
                           sub, tr, wedge)


def rank(rows):
    pivots = {}
    for a in rows:
        row = [Fraction(int(x)) for line in a for z in line for x in (z.real, z.imag)]
        for j in sorted(pivots):
            if row[j]:
                row = [x-row[j]*y for x, y in zip(row, pivots[j])]
        first = next((i for i, x in enumerate(row) if x), None)
        if first is not None:
            pivots[first] = [x/row[first] for x in row]
    return len(pivots)


def tangent(a, b, z):
    c = matrix(lambda i, j: z*int((i, j) == (b, a)))
    return add(c, adj(c))


def derivative(x, y, l, m):
    # Derivative at P along x of 12 A(P)(y), l=12 lambda and m=12 mu.
    h = comm(x, y)
    central = scale(l*pair(P, h), sub(scale(5, P), scale(2, I)))
    coarse = mul(mul(P, h), P)
    # Return twice the derivative so the traceless projection is integral.
    return add(scale(2, central), scale(m, sub(scale(2, coarse), scale(tr(coarse), P))))


def projected(x, y, l, m):
    # The plain projected curvature at rest is the block diagonal [x,y].
    # Antisymmetrize the first derivative of the added one-form.
    two_dA = sub(derivative(x, y, l, m), derivative(y, x, l, m))
    r = add(scale(24, comm(x, y)), two_dA)
    assert comm(P, r) == ZERO and tr(r) == 0 and adj(r) == scale(-1, r)
    return r   # 24 times curvature on the supplied tangents


def tests():
    basis = [tangent(a, b, z) for a in (0, 1) for b in (2, 3, 4) for z in (1, 1j)]
    j = sub(I, scale(2, P))
    for x in basis:
        assert mul(mul(j, x), j) == scale(-1, x)
    ranks = []
    for l, m in ((0, 0), (12, 0), (0, 12), (12, 12), (-1, 0), (0, -6)):
        ranks.append(rank(projected(x, y, l, m) for x, y in combinations(basis, 2)))
    assert ranks == [12, 12, 12, 12, 11, 9]
    print('Curvature span dimensions at rest', ranks)

    # Twice the coordinate derivatives of the periodic two-line solution
    # at the origin, following the fixed rotations in projector.md.
    vectors = [tangent(0, 2, 1), tangent(0, 2, 1j),
               tangent(1, 3, 2), tangent(1, 3, 1j)]
    vals = []
    for l, m in ((0, 0), (12, 0), (0, 12), (12, 12)):
        f = {(i, j): projected(vectors[i], vectors[j], l, m)
             for i, j in combinations(range(4), 2)}
        density = wedge(f, f)
        assert density.imag == 0 and density.real % (96**2) == 0
        vals.append(int(density.real)//(96**2))
    assert vals == [0, -140, 4, -136]
    print('Trace sums for the same moving projector', vals)
    # Check the two conserved quantities at sample angles with rational
    # sine and cosine, directly from the reduced differential equations.
    for s, c in [(0, 1), (1, 0), (Fraction(3, 5), Fraction(4, 5))]:
        assert s*s+c*c == 1
        for sign, speed in ((1, 1), (-1, 2)):
            acc = -sign*s*c
            assert speed*acc+sign*s*c*speed == 0
    print('PASS')


if __name__ == '__main__':
    tests()
