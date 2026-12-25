"""Forward Taylor calculation of the reduced Bianchi I matrix.

Run with Python 3.12 and python-flint 0.9.0.  build() returns the unscaled
26 by 14 array.  Each entry is a FLINT integer polynomial in the variables
below, reduced modulo d1*d2*d3 - 1.  Thus a term with exponents (a,b,c,i,j,k)
represents d1**(a-c) * d2**(b-c) * p1**i * p2**j * p3**k.
"""

from math import comb

from flint import fmpz_mpoly_ctx

RING = fmpz_mpoly_ctx.get(("d1", "d2", "d3", "p1", "p2", "p3"))
D1, D2, D3, P1, P2, P3 = RING.gens()
RELATION = D1 * D2 * D3 - 1
ORDER = 3
AXES = range(3)
CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
UPPER = tuple((i, j) for i in AXES for j in AXES if i <= j)
CUT = {0, 6, 7, 8, 10, 11, 14, 15, 16, 17}


class Jet(tuple):
    """Entry n is the nth prime derivative, i.e. n! times the Taylor coefficient."""

    def __add__(self, other):
        return Jet(a + b for a, b in zip(self, other))

    def __sub__(self, other):
        return Jet(a - b for a, b in zip(self, other))

    def __mul__(self, other):
        return Jet(
            sum(comb(n, k) * self[k] * other[n - k] for k in range(n + 1)) % RELATION
            for n in range(ORDER + 1)
        )

    def integrate(self, initial):
        """Solve x' = self with x(0) = initial[0] to the truncation order."""
        return Jet((initial[0], *self[:-1]))


def constant(x):
    if isinstance(x, int):
        x = RING.constant(x)
    return Jet((x,) + (RING.constant(0),) * ORDER)


ZERO, ONE = constant(0), constant(1)


def matrix(entry):
    return [[entry(i, j) for j in AXES] for i in AXES]


def diagonal(i, j, value):
    return value if i == j else ZERO


def trace(Y):
    return sum((Y[i][i] for i in AXES), ZERO)


def J(Y):
    t = trace(Y)
    return matrix(lambda i, j: diagonal(i, j, t) - Y[j][i])


def M(Y, p, sign):
    """J(Y) + sign [p]_cross Y, taking a cross product on each column."""
    result = J(Y)
    for i, a, b in CYCLIC:
        for j in AXES:
            result[i][j] += sign * (p[a] * Y[b][j] - p[b] * Y[a][j])
    return result


def inverse(d):
    # The prime evolution preserves the unit product.
    return [d[j] * d[k] for i, j, k in CYCLIC]


def background():
    """Integrate d' = 3 - S*d and p' = -R*p by truncated Picard iteration."""
    d0 = list(map(constant, (D1, D2, D3)))
    p0 = list(map(constant, (P1, P2, P3)))
    d, p = d0, p0
    for _ in range(ORDER):
        r = inverse(d)
        S = sum(r, ZERO)
        d = [(constant(3) - S * d[i]).integrate(d0[i]) for i in AXES]
        p = [(ZERO - r[i] * p[i]).integrate(p0[i]) for i in AXES]
    assert d[0] * d[1] * d[2] == ONE
    return d, p, inverse(d)


def sector(column, sign, d, p, r):
    """Follow one initial basis vector in one of the two Fourier sectors."""
    # Coordinates 0..8 and 9..17 represent L and N.  The last six
    # coordinates of the 24-dimensional space specify the symmetric q.
    U0 = matrix(
        lambda i, j: (
            ONE if column == 3 * i + j else sign if column == 9 + 3 * i + j else ZERO
        )
    )
    q0 = matrix(
        lambda i, j: (
            ONE
            if column >= 18 and UPPER[column - 18] == (min(i, j), max(i, j))
            else ZERO
        )
    )
    curvature = M(U0, p, sign)
    # Only the constant coefficient of the elimination formula supplies
    # initial V. All higher coefficients of V come from its evolution.
    V0 = matrix(lambda i, j: q0[i][j] - constant((d[i] * curvature[j][i])[0]))

    spatial = []
    for l, i, j in CYCLIC:
        divergence = sum((p[a] * V0[a][l] for a in AXES), ZERO)
        gauss = (
            V0[i][j] - d[i] * U0[i][j] - V0[j][i] + d[j] * U0[j][i] + sign * divergence
        )
        spatial.append(gauss[0])
    spatial.append((sum((r[i] * V0[i][i] for i in AXES), ZERO) - trace(curvature))[0])

    U, V = U0, V0
    S = sum(r, ZERO)
    # Each evaluation and integration of the coupled right-hand sides
    # fixes one further Taylor order. Use the old U and V for both.
    for _ in range(ORDER):
        t = sum((r[i] * V[i][i] for i in AXES), ZERO)
        JU = J(U)
        curl = M(J(M(U, p, sign)), p, sign)
        dU = matrix(lambda i, j: r[i] * (diagonal(i, j, t) - V[j][i] * r[j] - U[i][j]))
        dV = matrix(lambda i, j: JU[i][j] + curl[i][j] + (r[i] - S) * V[i][j])
        U = matrix(lambda i, j: dU[i][j].integrate(U0[i][j]))
        V = matrix(lambda i, j: dV[i][j].integrate(V0[i][j]))

    curvature = M(U, p, sign)
    q = matrix(lambda i, j: V[i][j] + d[i] * curvature[j][i])
    assert all(q[i][j][0] == q0[i][j][0] for i in AXES for j in AXES)
    return spatial, [q[i][j][n] for n in range(1, ORDER + 1) for i, j in UPPER]


def build():
    """Rows are spatial sums, spatial differences, then metric differences."""
    bg = background()
    columns = []
    for column in range(24):
        if column in CUT:
            continue
        plus, qp = sector(column, ONE, *bg)
        minus, qm = sector(column, constant(-1), *bg)
        columns.append(
            [a + b for a, b in zip(plus, minus)]
            + [a - b for a, b in zip(plus, minus)]
            + [a - b for a, b in zip(qp, qm)]
        )
    return [list(row) for row in zip(*columns)]


if __name__ == "__main__":
    rows = build()
    print(f"{len(rows)} rows, {len(rows[0])} columns")
    for index, row in enumerate(rows):
        print(index, *row, sep="\t")
