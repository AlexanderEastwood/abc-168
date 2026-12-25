"""Independent prime-field check. Every column is a perturbation of an actual
component of a form. Order in u is Taylor order. Python 3.8+ standard library only."""

from itertools import permutations, combinations

p = 65537
I = 256
assert (I * I + 1) % p == 0


def inv(x):
    return pow(x % p, -1, p)


def pivots(mat):
    """Column pivots by forward elimination without external libraries."""
    n = 0
    out = []
    for j in range(len(mat[0])):
        t = next((r for r in range(n, len(mat)) if mat[r][j]), None)
        if t is None:
            continue
        mat[n], mat[t] = mat[t], mat[n]
        z = inv(mat[n][j])
        src = [(a, b * z % p) for a, b in enumerate(mat[n]) if b and a > j]
        for row in mat[n + 1 :]:
            q = row[j]
            if q:
                for a, b in src:
                    row[a] = (row[a] - b * q) % p
                row[j] = 0
        n += 1
        out.append(j)
    return out


axes = range(3)
sgns = (1, -1)


def parity(a, b):
    return (-1) ** sum(
        1 for i in range(4) for j in range(i) if a >> i & 1 and b >> j & 1
    )


sign = {(a, b): parity(a, b) for a in range(16) for b in range(16) if not a & b}


def const(x):
    return Form({(0, 0, -1): x % p})


class Form(dict):
    # Key = wedge bitmask, order, variable number (-1 is background).
    def __add__(a, b):
        if type(b) == int:
            b = const(b)
        c = Form(a)
        for j, t in b.items():
            c[j] = (c.get(j, 0) + t) % p
        return c

    __radd__ = __add__

    def __neg__(a):
        return (-1) * a

    def __sub__(a, b):
        return a + (-b)

    def __mul__(a, b):
        if type(b) == int:
            b = const(b)
        c = Form()
        for (ma, x, j), t in a.items():
            for (mb, y, l), u in b.items():
                if ma & mb or x + y > N or min(j, l) >= 0:
                    continue
                z = ma | mb, x + y, max(j, l)
                c[z] = (c.get(z, 0) + sign[ma, mb] * t * u) % p
        return c

    __rmul__ = __mul__

    def d(a):
        c = Form()
        for (m, x, j), v in a.items():
            for b, h in enumerate([x] + [I * k if j >= 0 else 0 for k in wave]):
                e = 1 << b
                if e & m or not h:
                    continue
                z = m | e, x - int(b == 0), j
                c[z] = (c.get(z, 0) + sign[e, m] * v * h) % p
        return c


def binomial(b, num):
    v = 1
    a = Form()
    for n in range(N + 1):
        a[0, n, -1] = v
        v = v * (num - 3 * n) * inv(3 * b * (n + 1)) % p
    return a


def cross(a, b, i):
    l, r = (i + 1) % 3, (i + 2) % 3
    return a[l] * b[r] - a[r] * b[l]


def det(a):
    return sum(
        ((-1) ** sum(t[i] > t[j] for i, j in combinations(axes, 2)))
        * a[0][t[0]]
        * a[1][t[1]]
        * a[2][t[2]]
        for t in permutations(axes)
    )


def check(d, k, R, *, real_phi=True, mixed=True):
    global N, wave
    N, wave = R + 2, k
    assert d[0] * d[1] * d[2] % p == 1
    # Closed solution, coordinate u where phi=du dx^1 dx^2 dx^3/3.
    c = [binomial(b, 1) for b in d]
    rec = binomial(d[0], -1) * binomial(d[1], -1) * binomial(d[2], -1)
    u = Form({(0, 1, -1): 1})
    D = [(u + b) * rec for b in d]
    cols = []

    def perturb(tag, m, h):
        a = Form()
        for x in range(h + 1):
            a[m, x, len(cols)] = 1
            cols.append((tag, x))
        return a

    rows = []

    def eq(f, masks):
        for m in masks:
            for x in range(R + 1):
                assert not f.get((m, x, -1), 0), (x, m)
                rows.append(
                    {j: v for (n, y, j), v in f.items() if y == x and n == m and j >= 0}
                )

    phi = {}
    F = {}
    for s in sgns:
        phi[s] = const(inv(3)) + perturb(("phi", s), 0, R)
        A = [
            s * I * c[i] * Form({(2 << i, 0, -1): 1})
            + sum(perturb(("A", s, i, m), 1 << m, R + int(m > 0)) for m in range(4))
            for i in axes
        ]
        T = [[None] * 3 for _ in axes]
        for i in axes:
            for j in range(i, 3):
                T[i][j] = T[j][i] = (
                    perturb(("P", s, i, j), 0, R + 1) - int(i == j) * D[i]
                )
        eq(det(T) + 1, [0])
        F[s] = [A[i].d() + cross(A, A, i) * inv(2) for i in axes]
        B = [sum(T[i][j] * F[s][j] for j in axes) for i in axes]
        for i in axes:
            eq(B[i].d() + cross(A, B, i), [7, 11, 13, 14])
            for j in axes:
                eq(
                    s * I * inv(2) * F[s][i] * B[j]
                    + int(i == j) * phi[s] * Form({(15, 0, -1): 1}),
                    [15],
                )
    if real_phi:
        eq(phi[1] - phi[-1], [0])
    if mixed:
        for f in F[1]:
            for g in F[-1]:
                eq(f * g, [15])
    # Gauge rank comes from spatial A alone. Fix 10 spatial A components per order.
    sp = [
        j
        for j, ((name, *rest), n) in enumerate(cols)
        if name == "A" and rest[-1] > 0 and n == 0
    ]
    G = []
    for j in sp:
        (_, s, i, m), _ = cols[j]
        a = m - 1
        e = [int(a == l) for l in axes]
        row = []
        for z in range(10):
            lam = [int(z == (3 if s < 0 else 0) + l) for l in axes]
            val = I * (
                k[a] * lam[i]
                + s * cross(e, lam, i)
                + s * int(z == 6) * e[i] * inv(3 * d[i])
            ) - s * k[a] * int(z == 7 + i)
            row.append(val % p)
        G.append(row)
    pivot = pivots([list(r) for r in zip(*G)])
    assert len(pivot) == 10
    fixed = {cols[sp[i]][0] for i in pivot}
    keep = [j for j, (tag, n) in enumerate(cols) if tag not in fixed]
    initial = [
        j
        for j in keep
        if cols[j][1] == 0
        and (cols[j][0][0] == "P" or (cols[j][0][0] == "A" and cols[j][0][-1] != 0))
    ]
    assert len(initial) == 20

    def rank(cols):
        return len(pivots([[t.get(j, 0) for j in cols] for t in rows]))

    full = rank(keep)
    aux = rank([j for j in keep if j not in initial])
    if mixed and real_phi:
        assert len(keep) == 20 + 28 * (R + 1) and aux == 28 * (R + 1)
    print(
        f"d={d} k={k} R={R} rows={len(rows)} kept={len(keep)} rank={full} aux={aux} free={len(keep)-full} difference={full-aux}",
        flush=True,
    )
    return full, aux, len(keep)


if __name__ == "__main__":
    d = (inv(2), 1, 2)
    for b, k, rr in [
        (d, (1, 2, 3), 1),
        (d, (0, 8, 0), 3),
        (d, (1, 0, 2), 2),
        ((2, 2, inv(4)), (0, 0, 1), 3),
        ((1, 1, 1), (0, 8, 0), 3),
    ]:
        for r in range(rr + 1):
            full, aux, n = check(b, k, r)
        assert n - full == (4 if b == (1, 1, 1) else 0)
    for real, mix in [(False, True), (True, False), (False, False)]:
        print(f"Finite-order diagnostic only, real_phi={real}, mixed={mix}")
        for k, r in [((1, 2, 3), 1), ((0, 8, 0), 3)]:
            check(d, k, r, real_phi=real, mixed=mix)
