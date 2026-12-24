"""Finite checks for wavescore.md. Exact integers and rationals, standard library only."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import prod


def word(s):
    a, b, c, d = 1, 0, 0, 1
    for letter in s:
        e, f, g, h = {"A": (1, 0, 2, 1), "C": (0, 1, -1, 2)}[letter]
        a, b, c, d = ((e*a+f*c) % 7, (e*b+f*d) % 7,
                      (g*a+h*c) % 7, (g*b+h*d) % 7)
    return a, b, c, d


def arithmetic():
    assert word("ACAAAC") == (1, 1, 0, 1)
    a, b, c, d = word("CCAC")
    assert b == c == 0 and a*d % 7 == 1
    assert (a, d) == (3, 5)
    assert {1, (-d) % 7, d*d % 7} == {1, 2, 4} and pow(-d, 3, 7) == 1
    exponents = tuple((j*j*4) % 7 for j in (1, 2, 3))
    assert exponents == (4, 2, 1)
    # Each ratio is nonreal since it differs from its own conjugate.
    assert all(2*(i-j) % 7 != 0 for i, j in combinations(exponents, 2))
    print("ACAAAC gives the shear; CCAC cycles three lines; all three phase ratios nonreal")


def rank(rows):
    # Sparse rational elimination on the evaluation matrix of monomials.
    pivots = {}
    for row in rows:
        a = dict(row)
        while a:
            k = min(a)
            v = a[k]
            if k not in pivots:
                pivots[k] = {j: Q(x, v) for j, x in a.items()}
                break
            for j, x in pivots[k].items():
                a[j] = a.get(j, 0)-v*x
                if not a[j]:
                    del a[j]
    return len(pivots)


def directions():
    points = [{i: 1} for i in range(8)]
    points.extend({i: 1, j: sign} for i, j in combinations(range(8), 2)
                  for sign in (-1, 1))
    points.extend({i: 1, j: 1, k: 1} for i, j, k in combinations(range(8), 3))
    assert len(points) == 120
    for degree, target in [(2, 36), (3, 120)]:
        rows = ({m: prod(pt[i] for i in m) for m in
                 combinations_with_replacement(sorted(pt), degree)} for pt in points)
        assert rank(rows) == target
    print("120 settings: evaluation ranks 36 quadratic and 120 cubic")


def diag_rotation():
    x, y = (1, -1, 0), (1, 1, -2)
    dot = lambda a, b: sum(r*s for r, s in zip(a, b))
    assert (dot(x, x), dot(y, y), dot(x, y)) == (2, 6, 0)
    k = Q(1, 2)
    eigenvalues = tuple(1/(6*(1+b*k)) for b in (-1, 0, 1))
    assert eigenvalues == (Q(1, 3), Q(1, 6), Q(1, 9))
    # H=y/sqrt(6), K(H)=-k*x/sqrt(2). Clear sqrt(6) from the cubic.
    assert k*k*dot(y, [v*v for v in x])/2 == Q(1, 4)
    # Test the product rule behind the obstruction on an actual frequency
    # pair A=|0><1| and its adjoint, before and after scalar projection.
    a = [[int(i == 0 and j == 1) for j in range(3)] for i in range(3)]
    b = list(zip(*a))
    def mul(u, v):
        return [[dot(row, col) for col in zip(*v)] for row in u]
    assert mul(a, a) == [[0]*3 for _ in range(3)]
    fixed = [mul(a, b)[j][j]+mul(b, a)[j][j] for j in range(3)]
    assert fixed == [1, 1, 0]
    assert [3*r-sum(fixed) for r in fixed] == [1, 1, -2]
    print("Quadratic-only example: allowed failure eigenvalues, nonzero cubic")
    print("Rank-one square-zero test: projected anticommutator is nonzero")


def scores():
    s, a = 1-3*Q(1, 6), 1-3*Q(1, 3)
    assert s == Q(1, 2) and (s+a)/2 == Q(1, 4)
    for k, expected in enumerate([Q(3, 4), Q(15, 16), Q(1)], 1):
        # The normalized rank-k projector tested against itself.
        trace = Q(1, k)
        shift = (3*trace-1)/8
        eta = 1-shift
        assert eta == expected == (9-Q(3, k))/8
        loss_trace = 3-trace
        assert 3*loss_trace/8 == eta
    print("One-frame counterexample and sharp strengths 3/4, 15/16, 1")


if __name__ == "__main__":
    arithmetic()
    directions()
    diag_rotation()
    scores()
