"""Fresh normalized covariant Fourier calculation. Run using python-flint 0.9."""

from flint import fmpz_mpoly_ctx
from itertools import product

ring = fmpz_mpoly_ctx.get(("a", "b", "c", "x", "y", "z"))
a, b, c, x, y, z = ring.gens()
d = (a, b, c)
r = (b * c, c * a, a * b)
p = (x, y, z)
S = sum(r)
n = range(3)
IJ = list(product(n, repeat=2))
up = [(i, j) for i, j in IJ if i <= j]
Z = ring.constant(0)
one = Z + 1


def mat(f):
    return [[f(i, j) for j in n] for i in n]


def diag(t):
    return mat(lambda i, j: t[i] if i == j else Z)


def T(g):
    return mat(lambda i, j: g[j][i])


def J(g):
    return mat(lambda i, j: (sum(g[l][l] for l in n) if i == j else Z) - g[j][i])


def plus(*gs):
    return mat(lambda i, j: sum(h[i][j] for h in gs))


def mul(t, g):
    return mat(lambda i, j: t * g[i][j])


def L(t, g):
    return mat(lambda i, j: t[i] * g[i][j])


def cross(t):
    return [[Z, -t[2], t[1]], [t[2], Z, -t[0]], [-t[1], t[0], Z]]


def times(h, g):
    return mat(lambda i, j: sum(h[i][l] * g[l][j] for l in n))


def M(h, s):
    return plus(J(h), mul(s, times(cross(p), h)))


def norm(f):
    coeff = {}
    for k, t in f.terms():
        m = min(k[:3])
        j = tuple(i - m for i in k[:3]) + k[3:]
        coeff[j] = coeff.get(j, 0) + t
    return ring.from_dict(coeff)


def reset(g):
    return mat(lambda i, j: norm(g[i][j]))


def wide(h):
    return [h[i][j] for i, j in IJ]


def tr(h):
    return sum(h[i][i] for i in n)


def small(h):
    return [h[i][j] for i, j in up]


def flatten(g):
    return wide(g[0]) + wide(g[1])


def unflat(i):
    return mat(lambda j, k: one if 3 * j + k == i else Z)


def dotpoly(f):
    return norm(
        sum(
            f.derivative(i) * u
            for i, u in enumerate([3 - S * g for g in d] + [-r[i] * p[i] for i in n])
        )
    )


def evolution(g, s):
    h, v = g
    m = M(h, s)
    u = mat(
        lambda i, j: r[i] * ((tr(L(r, v)) if i == j else Z) - r[j] * v[j][i] - h[i][j])
    )
    w = plus(J(h), M(J(m), s), L([t - S for t in r], v))
    return reset(u), reset(w)


def Q(g, s):
    return plus(g[1], L(d, T(M(g[0], s))))


def constraints(h, v, s):
    g = [
        sum(
            (v[i][j] - d[i] * h[i][j]) - (v[j][i] - d[j] * h[j][i])
            for i, j in [((l + 1) % 3, (l + 2) % 3)]
        )
        + s * sum(p[i] * v[i][l] for i in n)
        for l in n
    ]
    return g + [tr(L(r, v)) - tr(M(h, s))]


def transpose(mat):
    return [list(c) for c in zip(*mat)]


def mv(F, w):
    return [norm(sum(g * v for g, v in zip(row, w))) for row in F]


def blocks(s, order):
    base = [(unflat(j), unflat(j - 9)) for j in range(18)]
    flow = [flatten(evolution(h, s)) for h in base]
    rows = transpose([small(Q(h, s)) for h in base])
    out = [rows]
    for l in range(order):
        rows = [
            [norm(dotpoly(f) + g) for f, g in zip(row, mv(flow, row))] for row in rows
        ]
        out.append(rows)
    return out


def proj(X, Y, q, s):
    u = plus(X, mul(s, Y))
    v = plus(q, L([-i for i in d], T(M(u, s))))
    return u, v


def full(order=2):
    plusrows = blocks(1, order)
    minusrows = blocks(-1, order)
    cols = []
    for l in range(24):
        X = unflat(l)
        Y = unflat(l - 9)
        q = mat(lambda i, j: one if up.index((min(i, j), max(i, j))) + 18 == l else Z)
        A = proj(X, Y, q, 1)
        B = proj(X, Y, q, -1)
        g = constraints(*A, 1)
        h = constraints(*B, -1)
        vec = [norm(j + k) for j, k in zip(g, h)] + [norm(j - k) for j, k in zip(g, h)]
        for m in range(1, order + 1):
            f = mv(plusrows[m], flatten(A))
            t = mv(minusrows[m], flatten(B))
            vec.extend(norm(j - k) for j, k in zip(f, t))
        cols.append(vec)
    return transpose(cols)


def gauge():
    for l in range(10):
        e = [one if i == l else Z for i in range(10)]
        al, be, v, t = e[:3], e[3:6], e[6:9], e[9]
        X = plus(cross(al), mat(lambda i, j: p[i] * v[j]), diag([t * w for w in r]))
        Y = plus(cross(be), mat(lambda i, j: p[i] * al[j]))
        v = [h - j for h, j in zip(v, be)]
        pv = sum(v[i] * p[i] for i in n)
        q = mat(
            lambda i, j: ((2 * pv * d[i] + (1 + S * d[i]) * t) if i == j else Z)
            - p[i] * d[i] * v[j]
            - p[j] * d[j] * v[i]
        )
        yield wide(X) + wide(Y) + small(q)


def restrict(W):
    cut = [0, 6, 7, 8, 10, 11, 14, 15, 16, 17]
    return [[f for i, f in enumerate(row) if i not in cut] for row in W]


def compact(W):
    ans = []
    monos = []
    for row in W:

        def proj(k):
            return (k[0] - k[2], k[1] - k[2]) + k[3:]

        m, n = [min(proj(k)[i] for f in row for k, v in f.terms()) for i in (0, 1)]
        monos.append((m, n))

        def shift(k):
            i, j, *p = proj(k)
            return (i - m, j - n, 0, *p)

        ans.append([ring.from_dict({shift(k): v for k, v in f.terms()}) for f in row])
    return ans, monos


def det(A):
    A = [row[:] for row in A]
    N = len(A)
    sg = 1
    prev = one
    for k in range(N - 1):
        z = sorted(
            (len(A[i][j]), i, j) for i in range(k, N) for j in range(k, N) if A[i][j]
        )
        if not z:
            return Z
        _, i, j = z[0]
        if i != k:
            A[i], A[k] = A[k], A[i]
            sg = -sg
        if j != k:
            for row in A:
                row[j], row[k] = row[k], row[j]
            sg = -sg
        pivot = A[k][k]
        for i in range(k + 1, N):
            for j in range(k + 1, N):
                A[i][j] = (pivot * A[i][j] - A[i][k] * A[k][j]) / prev
        prev = pivot
    return sg * A[-1][-1]
