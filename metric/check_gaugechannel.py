"""Exact finite checks for the binary gauge instrument. Python >= 3.9."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, prod
from collections import Counter


def T(a):
    return [list(x) for x in zip(*a)]


def scale(a, s):
    return [[s*x for x in row] for row in a]


def mm(a, b):
    cols = T(b)
    assert len(a[0]) == len(b)
    return [[sum(x*y for x, y in zip(r, c)) for c in cols] for r in a]


def diagonal(v):
    return [[x*(i == j) for j in range(len(v))] for i, x in enumerate(v)]


def gram(a):
    return mm(T(a), a)


def join(a, b):
    return [x+y for x, y in zip(a, b)]


def wedge(x, y):
    pairs = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]
    return [x[i]*y[j]-x[j]*y[i] for i, j in pairs]


def controllers():
    # Basis of simple timelike comparisons. Spatial columns have
    # identity spatial block. The first three have time-space block 2I.
    one = diagonal([1]*3)
    u = [2, 0, 0, 0]
    v = [[2]+r for r in one]
    assert all(x[0] > 0 and x[0]**2 > sum(i*i for i in x[1:]) for x in [u]+v)
    B = [wedge(u, x) for x in v]
    B.extend(wedge(v[i], v[j]) for i, j in [(1, 2), (2, 0), (0, 1)])
    assert T(B)[:3][0][:3] == [2, 0, 0]
    assert [r[3:] for r in B[3:]] == one

    # Real and imaginary parts of (2 T_i tensor I)|singlet> times sqrt(2).
    # The three quaternion matrices are diag(i,-i), [[0,1],[-1,0]],
    # and [[0,i],[i,0]], respectively.
    bell = T([[0, 0, 0, 0, 0, 1, 1, 0],
              [-1, 0, 0, -1, 0, 0, 0, 0],
              [0, 0, 0, 0, -1, 0, 0, 1]])
    assert gram(bell) == scale(one, 2)
    rot = [[1, -2, -2], [-2, 1, -2], [-2, -2, 1]]
    rot = scale(rot, Q(1, 3))
    assert gram(rot) == one
    trials = 0
    for s, t, z in product(range(-1, 2), repeat=3):
        A = [[1, s, z], [0, 1, t], [0, 0, 1]]
        inv = [[1, -s, s*t-z], [0, 1, -t], [0, 0, 1]]
        assert mm(inv, A) == one
        P = scale(inv, Q(1, 2))+T(A)
        assert mm(T(P), P[3:]+P[:3]) == one
        # S positive symmetric, X = S^2. Realize f = [S A, S A^{-T}/2].
        for d in [(1, 1, 1), (1, 2, 3), (1, 1, 3)]:
            S = mm(rot, mm(diagonal(d), T(rot)))
            f = join(mm(S, A), scale(mm(S, T(inv)), Q(1, 2)))
            fJ = [r[3:]+r[:3] for r in f]
            X = mm(fJ, T(f))
            assert X == gram(S) and mm(P, S) == T(fJ)
            assert mm(f, P) == S
            # Decompose each canonical probe into the common stage basis.
            coeffs = []
            for p in T(P):
                residual = [p[i]-sum(p[j]*B[j][i] for j in range(3, 6))
                            for i in range(3)]
                coeffs.append([Q(1, 2)*x for x in residual]+p[3:])
            assert mm(T(B), T(coeffs)) == P
            # Singlet normalization, generator half, and two projections.
            response = mm(mm(f, T(B)), T(coeffs))
            click = scale(gram(mm(bell, response)), Q(1, 2*4*4*3))
            assert click == scale(X, Q(1, 48))
            trials += 1
    print("Timelike probe decomposition and singlet effect X/48:", trials)


def binary():
    # Quarter-circle rational unit vectors w = (sqrt(e),sqrt(1-e)).
    points = []
    for i in range(7):
        t = Q(i, 6)
        points.append((2*t/(1+t*t), (1-t*t)/(1+t*t)))
    n = 0
    for w in combinations_with_replacement(points, 3):
        e = [x*x for x, _ in w]
        a, m, b = e
        C = mm(w, T(w))
        delta = (1-C[0][2])/2
        assert 4*delta == sum((x-y)**2 for x, y in zip(w[0], w[2]))
        assert (delta == 0) == (a == b)
        assert (w[0][0]+w[2][0])**2+(w[0][1]+w[2][1])**2 == 4*(1-delta)

        # Block formula, with decoder allowed to see three individual bits.
        z = [(x+y)/2 for x, y in zip(w[0], w[2])]
        assert all(sum(x*y for x, y in zip(r, z)) >= 1-delta for r in w)
        overlap3 = 0
        for bits in product(range(2), repeat=3):
            amplitudes = [prod(w[i][b] for i, b in zip(word, bits))
                          for word in product((0, 2), repeat=3)]
            overlap3 += (sum(amplitudes)/8)**2
        assert overlap3 == (1-delta)**3

        # Guaranteed restoration filters including zero-probability events.
        success = []
        for k in (0, 1):
            sv = [r[k] for r in w]
            filter_diag = [min(sv)/x if x else 0 for x in sv]
            assert all(0 <= x <= 1 for x in filter_diag)
            assert [x*y for x, y in zip(sv, filter_diag)] == [min(sv)]*3
            success.append(min(sv)**2)
        assert sum(success) == 1-b+a
        if a < b:
            # Middle-eigenvalue code, using squared amplitudes.
            lo, hi = (b-m)/(b-a), (m-a)/(b-a)
            assert lo+hi == 1 and lo*a+hi*b == m
            axes = [[(x-a)/(b-a) for x in e], [(b-x)/(b-a) for x in e]]
            assert all(sum(row) == 1 for row in zip(*axes))
            assert all(sum(x > 0 for x in r) <= 2 for r in axes)
        # Positive semidefinite certificate for the trace-distance bound.
        # Test all principal minors of delta*I - (input-output), with
        # irrational square roots cancelling in each determinant.
        for i in range(7):
            for j in range(7-i):
                p = [Q(i, 6), Q(j, 6), Q(6-i-j, 6)]
                d = [1-C[k][(k+1) % 3] for k in range(3)]
                squares = [p[k]*p[(k+1) % 3]*d[k]**2 for k in range(3)]
                assert delta >= 0 and max(squares) <= delta**2
                det = delta**3-delta*sum(squares)-2*prod(p)*prod(d)
                overlap = mm([p], mm(C, T([p])))[0][0]
                assert det >= 0 and overlap >= 1-delta
                if i == 3 and j == 0:
                    assert det == 0 and overlap == 1-delta
                n += 1
    print("Exact filter, overlap and trace-distance tests:", n)


def records():
    effects = ([1, 2, 5], [6, 5, 2])  # Common denominator 7.
    total_words = 0
    for n in range(1, 7):
        groups = {}
        for word in product(range(3), repeat=n):
            distribution = [1]
            for x in word:
                p, q = (r[x] for r in effects)
                distribution = [p*u+q*v for u, v in
                                zip(distribution+[0], [0]+distribution)]
            assert sum(distribution) == 7**n
            key = tuple(word.count(x) for x in range(3))
            assert groups.setdefault(key, distribution) == distribution
            total_words += 1
        assert len(groups) == comb(n+2, 2)
        prob = sum(prod(min(effects[bit]) for bit in s)
                   for s in product(range(2), repeat=n))
        assert Q(prob, 7**n) == Q(3, 7)**n
    print("Total-count distributions and separate exact probabilities:", total_words)

    # Full basis for the permutation-invariant algebra on three sites.
    words = list(product(range(3), repeat=3))
    orbits = {}
    for x in words:
        for y in words:
            key = tuple(sorted(zip(x, y)))
            orbits.setdefault(key, []).append((x, y))
    assert len(orbits) == comb(11, 8)
    # Orthogonal two-mode code (unnormalized), independent of the device.
    support = [(0, 0, 1), (0, 1, 0), (1, 0, 0)]
    u = Counter(dict(zip(support, [1, -1, 0])))
    v = Counter(dict(zip(support, [1, 1, -2])))
    for pairs in orbits.values():
        compress = lambda a, b: sum(a[x]*b[y] for x, y in pairs)
        assert compress(u, v) == compress(v, u) == 0
        assert 3*compress(u, u) == compress(v, v)
    print("Universal three-site code, all orbit matrices:", len(orbits))


if __name__ == "__main__":
    controllers()
    binary()
    records()
