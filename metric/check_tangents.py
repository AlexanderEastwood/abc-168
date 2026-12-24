"""Local Einstein constraint pivots and an exact nonlinear axis extension."""
from fractions import Fraction as F
from itertools import product


I = range(3)
Z = 2
PAIRS = tuple((i, j) for i in I for j in I if i <= j)


def det(a):
    return sum(a[0][j] * (a[1][(j+1) % 3] * a[2][(j+2) % 3]
                         - a[1][(j+2) % 3] * a[2][(j+1) % 3]) for j in I)


def sample_inverse_metrics():
    # Q = L L^T, with L invertible and lower triangular.
    for a, b, c in product((-2, -1, 0, 1, 2), repeat=3):
        l = ((F(1), F(0), F(0)),
             (F(a, 2), F(1 + a*a), F(0)),
             (F(b, 3), F(c, 4), F(1 + b*b, 2)))
        yield [[sum(u*v for u, v in zip(x, y)) for y in l] for x in l]


def normal_block(Q):
    # Take first metric derivatives zero, and only a zz second derivative u.
    # Scalar curvature at this jet is the principal coefficient since
    # all products of Christoffels vanish. Indices start at zero.
    for a, b in PAIRS:
        u = [[int((min(i, j), max(i, j)) == (a, b)) for j in I] for i in I]

        def d_gamma(d, k, i, j):
            if d != Z:
                return 0
            return sum(Q[k][n] * ((i == Z)*u[j][n] + (j == Z)*u[i][n]
                                  - (n == Z)*u[i][j]) for n in I) / 2

        coeff = sum(Q[i][j] * (d_gamma(k, k, i, j) - d_gamma(j, k, i, k))
                    for i, j, k in product(I, repeat=3))
        expected = (Q[Z][a]*Q[Z][b] - Q[Z][Z]*Q[a][b]) * (1 + (a != b))
        assert coeff == expected
        if (a, b) == (0, 0):
            pivot = coeff

    # Momentum from divergence of K - q tr(K) with only K_z nonzero.
    cols = []
    for a, b in ((0, Z), (1, Z), (0, 0)):
        v = [[int((min(i, j), max(i, j)) == (a, b)) for j in I] for i in I]
        tr = sum(Q[i][j]*v[i][j] for i in I for j in I)
        cols.append([sum(Q[j][Z]*v[i][j] for j in I) - (i == Z)*tr for i in I])
    matrix = [list(row) for row in zip(*cols)]
    assert matrix == [[Q[Z][Z], 0, Q[0][Z]], [0, Q[Z][Z], 0],
                      [-Q[0][Z], -Q[1][Z], -Q[0][0]]]
    assert det(matrix) == Q[Z][Z]*pivot < 0


def axis_extension():
    def a(s, t):
        b, c = 1+s, 1+t
        return (3-b*c)/(b+c)

    count = 0
    for s, t in product((F(i, 8) for i in range(-4, 5)), repeat=2):
        b, c = 1+s, 1+t
        x = a(s, t)
        assert (x+b+c)**2 - x*x - b*b - c*c == 6
        trial = a(s, F(0)) + a(F(0), t) - 1
        assert (trial == x) == (s*t == 0)
        quad = 1-s-t+(s*s+s*t+t*t)/2
        assert (b+c)*(quad-x) == (s+t)*(s*s+s*t+t*t)/2
        count += 1
    return count


if __name__ == '__main__':
    n = 0
    for inverse in sample_inverse_metrics():
        normal_block(inverse)
        n += 1
    print(n, "positive inverse metrics: six scalar coefficients and momentum pivots")
    print(axis_extension(), "constant data pairs: exact constraints, axes, mixed term")
