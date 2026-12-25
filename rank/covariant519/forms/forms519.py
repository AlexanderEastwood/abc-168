#!/usr/bin/env python3
"""Exact 4D linearization of Krasnov & Mitsou (5.19), determinant case.
Run with Python 3 and python-flint. Everything is rational after removing
the displayed powers of i. Orders label Taylor coefficients, not derivatives.
"""

from itertools import product
from flint import fmpq as Q, fmpq_mat

I = range(3)
XYZ = range(1, 4)
SIGNS = (1, -1)
cyc = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def eps(a, b, c):
    return (a - b) * (b - c) * (c - a) // 2


def scalar(z):
    if isinstance(z, Jet):
        return z
    return Jet({(0, None): Q(z)}) if z else Jet({})


class Jet:
    """Truncated series including the coefficient linear in each variable."""

    def __init__(self, values):
        self.v = values

    def __neg__(self):
        return Jet({k: -v for k, v in self.v.items()})

    def __add__(self, other):
        vals = self.v.copy()
        for k, w in scalar(other).v.items():
            vals[k] = vals.get(k, 0) + w
            if not vals[k]:
                del vals[k]
        return Jet(vals)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        vals = {}
        for (m, c), v in self.v.items():
            for (n, d), w in scalar(other).v.items():
                if m + n > self.order or (c is not None and d is not None):
                    continue
                k = m + n, d if c is None else c
                vals[k] = vals.get(k, 0) + v * w
                if not vals[k]:
                    del vals[k]
        return Jet(vals)

    __rmul__ = __mul__

    def dt(self):
        return Jet({(m - 1, c): m * v for (m, c), v in self.v.items() if m})

    def dx(self, a):
        # Coefficient after division by i. The background has zero momentum.
        return Jet(
            {
                (m, c): self.k[a - 1] * v
                for (m, c), v in self.v.items()
                if c is not None and self.k[a - 1]
            }
        )

    def coeff(self, n):
        return self.v.get((n, None), Q(0))

    def reciprocal(self):
        z = 1 / self.coeff(0)
        out = scalar(z)
        for n in range(1, self.order + 1):
            v = -z * (out * self).coeff(n)
            if v:
                out.v[n, None] = v
        return out


def bg(d0):
    c = [scalar(1) for _ in I]
    d = [scalar(x) for x in d0]
    assert d[0].coeff(0) * d[1].coeff(0) * d[2].coeff(0) == 1
    for n in range(Jet.order):
        w = [x.reciprocal() for x in d]
        dc = [c[i] * w[i] for i in I]
        dd = [3 - d[i] * sum(w) for i in I]
        for i in I:
            for x, y in [(c[i], dc[i]), (d[i], dd[i])]:
                v = y.coeff(n) / (n + 1)
                if v:
                    x.v[n + 1, None] = v
    assert not (d[0] * d[1] * d[2] - 1).v
    return c, d


def cross(x, y, i):
    j, l = (i + 1) % 3, (i + 2) % 3
    return x[j] * y[l] - x[l] * y[j]


def ad(x, T, i, j):
    return cross(x, [T[r, j] for r in I], i) + cross(x, [T[i, r] for r in I], j)


def system(d0, k, R):
    Jet.order, Jet.k = R + 2, k
    c, d = bg(d0)
    C = c[0] * c[1] * c[2]
    cols, rows = [], []

    def var(label, degree):
        vals = {}
        for m in range(degree + 1):
            col = label + (m,)
            cols.append(col)
            vals[m, col] = Q(1)
        return Jet(vals)

    def add(eq, lo=0, hi=R):
        eq = scalar(eq)
        for m in range(lo, hi + 1):
            assert eq.coeff(m) == 0, (m, eq.coeff(m))
            rows.append({j: v for (n, j), v in eq.v.items() if n == m})

    phi = C + var(("h",), R)
    F = {}
    P0 = {(i, j): -d[i] if i == j else scalar(0) for i, j in product(I, I)}
    U0 = [-x.reciprocal() for x in d]
    for s in SIGNS:
        # Actual A_0=q, A_a=i*A[a]. F[0,a] stores F_0a/i.
        A = {0: [var(("q", s, i), R) for i in I]}
        for a in XYZ:
            A[a] = [
                var(("a", s, a, i), R + 1) + (s * c[i] if a == i + 1 else 0) for i in I
            ]
        Qij = {}
        for i, j in product(I, I):
            if i <= j:
                Qij[i, j] = Qij[j, i] = var(("p", s, i, j), R + 1)
        P = {ij: P0[ij] + v for ij, v in Qij.items()}
        U = {
            (i, j): (U0[i] if i == j else 0) - U0[i] * Qij[i, j] * U0[j]
            for i, j in product(I, I)
        }
        # det(U) = det(U0)*(1-tr(U0*delta P)).
        det = -1 + sum(U0[i] * Qij[i, i] for i in I)
        # Eq. (4.17): H=(1+z)/z^2, z=det(U). At z=-1 its jet is
        # 1+z. The coefficient z H'(z) of U in U H_U U has jet below.
        coeff = -1 - 3 * (det + 1)
        add(det + 1, hi=R + 1)
        DP = {}
        for i, j in product(I, I):
            DP[0, i, j] = P[i, j].dt() + ad(A[0], P, i, j)
            for a in XYZ:
                DP[a, i, j] = P[i, j].dx(a) + ad(A[a], P, i, j)  # D_a P / i
        for a, b, r in cyc:
            for i in I:
                F[s, 0, a, i] = A[a][i].dt() - A[0][i].dx(a) + cross(A[0], A[a], i)
                F[s, b, r, i] = A[b][i].dx(r) - A[r][i].dx(b) - cross(A[b], A[r], i)
                F[s, r, b, i] = -F[s, b, r, i]
        # Spatial and temporal triples of DP_{ij} wedge F^j.
        for i in I:
            add(
                sum(DP[a, i, j] * F[s, b, r, j] for a, b, r in cyc for j in I), hi=R + 1
            )
            for a, b, r in cyc:
                add(
                    sum(
                        DP[0, i, j] * F[s, b, r, j]
                        + DP[b, i, j] * F[s, 0, r, j]
                        - DP[r, i, j] * F[s, 0, b, j]
                        for j in I
                    )
                )
        # E^a_i=P_ij F^j_br. Add 18 output coordinates at t=0.
        for a, b, r in cyc:
            for i in I:
                add(
                    sum(P[i, j] * F[s, b, r, j] for j in I)
                    - d0[i] * (i == a - 1)
                    - var(("e", s, a, i), 0),
                    hi=0,
                )

        def wedge(t, i, j):
            # F_s^i wedge F_t^j / i per coordinate volume.
            return sum(
                F[s, 0, a, i] * F[t, b, r, j] + F[s, b, r, i] * F[t, 0, a, j]
                for a, b, r in cyc
            )

        for i, j in product(I, I):
            if i <= j:
                add(-s * wedge(s, i, j) - 2 * phi * coeff * U[i, j])
            if s == -1:
                add(wedge(1, i, j))
    # Initial columns first. All other variables are existential.
    cols.sort(key=lambda x: not (x[0] in ("a", "e") and x[-1] == 0))
    idx = {x: i for i, x in enumerate(cols)}
    assert len(idx) == len(cols)
    M = fmpq_mat(len(rows), len(cols))
    for i, row in enumerate(rows):
        for j, v in row.items():
            M[i, idx[j]] = v
    # Infinitesimal gauge lambda_s(t) and diffeomorphism (T(t),-i*v(t)).
    G = fmpq_mat(len(cols), 10 * (R + 2))
    for n in range(R + 2):
        for j in range(10):
            m = 10 * n + j
            mon = Jet({(n, None): Q(1)})
            T = mon * (j == 6)
            v = [mon * (j == 7 + i) for i in I]

            def put(tag, value):
                for (p, _), z in scalar(value).v.items():
                    key = tag + (p,)
                    if key in idx:
                        G[idx[key], m] = z

            div = sum(k[i] * v[i] for i in I)
            put(("h",), (T * C).dt() + C * div)
            for block, s in enumerate(SIGNS):
                L = [mon * (j == 3 * block + i) for i in I]
                for i in I:
                    put(("q", s, i), L[i].dt() + s * c[i] * v[i].dt())
                    for l in range(i, 3):
                        put(("p", s, i, l), T * P0[i, l].dt() - ad(L, P0, i, l))
                    for a, b, r in cyc:
                        e_a = [s * c[h] * (a == h + 1) for h in I]
                        put(
                            ("a", s, a, i),
                            k[a - 1] * L[i]
                            + cross(e_a, L, i)
                            + T * e_a[i].dt()
                            + s * c[i] * k[a - 1] * v[i],
                        )
                        # E is spatial vector density; T has an extra tilting term.
                        E_i = d[i] * c[(i + 1) % 3] * c[(i + 2) % 3]
                        Ea = [d[h] * (a == h + 1) * c[b - 1] * c[r - 1] for h in I]
                        tilt = (
                            s
                            * d[i]
                            * c[i].dt()
                            * T
                            * (k[b - 1] * (i == r - 1) - k[r - 1] * (i == b - 1))
                        )
                        put(
                            ("e", s, a, i),
                            -cross(L, Ea, i)
                            + (T * E_i.dt() + E_i * div) * (a == i + 1)
                            - E_i * k[i] * v[a - 1]
                            + tilt,
                        )
    assert not any((M * G).entries()), "A gauge jet failed a four-form residual"
    return M, G, cols


def restrict(M, r1=0, r2=None, c1=0, c2=None):
    return fmpq_mat([row[c1:c2] for row in M.tolist()[r1:r2]])


def join(A, B):
    return fmpq_mat([x + y for x, y in zip(A.tolist(), B.tolist())])


def isotropic_columns(M, G, cols, k, R):
    """Four exact non-gauge solutions. See derivation.md for the ODE."""
    K2 = sum(x * x for x in k)
    assert K2
    axis = [int(i == next(j for j in I if k[(j + 1) % 3] or k[(j + 2) % 3])) for i in I]
    x = [cross(k, axis, i) for i in I]
    y = [cross(k, x, i) for i in I]
    tensors = [
        [[K2 * x[i] * x[j] - y[i] * y[j] for j in I] for i in I],
        [[x[i] * y[j] + y[i] * x[j] for j in I] for i in I],
    ]
    L = lambda X: [[-cross(k, X[i], j) for j in I] for i in I]

    def calc(f):
        return [[f(i, j) for j in I] for i in I]

    c = bg((1, 1, 1))[0][0]
    invc = c.reciprocal()
    Z = fmpq_mat(len(cols), 4)
    for col, (sign, H) in enumerate(product(SIGNS, tensors)):
        P = {s: calc(lambda i, j: scalar(H[i][j] * (sign == s))) for s in SIGNS}
        for n in range(R + 1):
            for s in SIGNS:
                LP = L(P[s])
                dP = calc(lambda i, j: -3 * P[s][i][j] - s * invc * LP[i][j])
                for i, j in product(I, I):
                    P[s][i][j].v[n + 1, None] = dP[i][j].coeff(n) / (n + 1)
        D = calc(lambda i, j: P[1][i][j] - P[-1][i][j])
        LS = L(calc(lambda i, j: P[1][i][j] + P[-1][i][j]))
        b = calc(lambda i, j: c * c * (LS[i][j] - c * D[i][j]) * Q(1, 2 * K2))
        Y = L(calc(lambda i, j: b[i][j] + c * D[i][j] * Q(1, 2)))
        a = {
            s: calc(lambda i, j: (b[i][j] + s * c * Y[i][j] * Q(1, K2)) * Q(1, 2))
            for s in SIGNS
        }
        La = {s: L(a[s]) for s in SIGNS}
        for ix, tag in enumerate(cols):
            if tag[0] == "p":
                _, s, i, j, n = tag
                Z[ix, col] = P[s][i][j].coeff(n)
            elif tag[0] in ("a", "e"):
                name, s, j, i, n = tag
                u = a[s][i][j - 1]
                if name == "e":
                    u = -c * c * P[s][i][j - 1] - s * c * u - La[s][i][j - 1]
                Z[ix, col] = u.coeff(n)
    assert not any((M * Z).entries())
    assert join(restrict(G, r2=36), restrict(Z, r2=36)).rank() == 14


def test(d0, k, R, expected=None):
    M, G, cols = system(d0, k, R)
    aux = restrict(M, c1=36)
    rank, auxrank = M.rank(), aux.rank()
    grank = restrict(G, r2=36).rank()
    codim = rank - auxrank
    assert grank + codim <= 36
    if any(k):
        assert grank == 10 and G.rank() == 10 * (R + 2)
    if expected is not None:
        assert codim == expected
    if any(k) and d0 == (1, 1, 1):
        isotropic_columns(M, G, cols, k, R)
    print(
        f"{tuple(map(str,d0))} k={k} R={R} matrix={M.nrows()}x{M.ncols()} "
        f"rank={rank} aux={auxrank} codim={codim} gauge={grank} "
        f"remaining={36-codim-grank}",
        flush=True,
    )
    return codim


if __name__ == "__main__":
    triaxial = (Q(1, 2), 1, 2)
    axial = (2, 2, Q(1, 4))
    iso = (1, 1, 1)
    for d0, k, sequence in [
        (triaxial, (1, 2, 3), [20, 26]),
        (triaxial, (0, 8, 0), [20, 24, 25, 26]),
        (iso, (1, 2, 3), [20, 22, 22, 22, 22]),
        (iso, (0, 8, 0), [20, 22, 22, 22, 22]),
        (triaxial, (1, 0, 2), [20, 25, 26]),
        (axial, (0, 0, 1), [20, 22, 24, 26]),
        (axial, (1, 2, 3), [20, 25, 26]),
        (triaxial, (0, 0, 0), [14, 19, 19, 19]),
    ]:
        for R, expected in enumerate(sequence):
            test(d0, k, R, expected)
