"""A bounded necessary-condition test, directly in a synchronous real coframe.

Use python-flint, rational arithmetic. No imports from the paper or scalar formula.
h=p-1, theta=h, sigma = +/- chiral sectors. A mode m means spatial
frequency m*k, k=(kx,0,kz). The matrices have spatial rows, internal columns.
"""

from flint import fmpq as R, fmpq_mat as M
from math import factorial
from itertools import product

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")


Z = M(3, 3)
I = M([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
P = M([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
Q = M([[0, 1, 0], [1, 0, 0], [0, 0, 0]])


def hat(x, y, z):
    return M([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def vee(A):
    return [A[2, 1], A[0, 2], A[1, 0]]


def basis(i, j):
    A = M(3, 3)
    A[i, j] = 1
    return A


full = [basis(i, j) for i, j in product(range(3), repeat=2)]
sym = [full[0], full[4], full[8], full[1] + full[3], full[2] + full[6], full[5] + full[7]]
stf = [full[0] - full[8], full[4] - full[8]] + sym[3:]
sk = [hat(int(i == 0), int(i == 1), int(i == 2)) for i in range(3)]
sig = (1, -1)
# Ordering of variables within one time coefficient
fields = [("L", sym), ("psi", [I])] + [
    (f + str(s), b) for s in sig for f, b in [("q", full), ("v", sk), ("C", stf)]
]
variables = [(f, b) for f, bs in fields for b in bs]
width = len(variables)
assert width == 41
order, depth = 3, 8


class Jet(dict):
    # amplitude, Fourier index, time degree -> 3 by 3 rational matrix
    def add(self, k, A):
        if k in self:
            A = A + self[k]
        if A != Z:
            self[k] = A
        else:
            self.pop(k, None)

    def __add__(self, G):
        out = Jet(self)
        for k, A in G.items():
            out.add(k, A)
        return out

    def __rmul__(self, a):
        if not a:
            return Jet()
        return Jet((k, R(a) * A) for k, A in self.items())

    def __neg__(self):
        return -1 * self

    def __sub__(self, G):
        return self + (-G)

    def __mul__(self, G):
        out = Jet()
        for (n, m, i), A in self.items():
            for (d, e, j), B in G.items():
                if n + d <= order and i + j <= depth:
                    out.add((n + d, m + e, i + j), A * B)
        return out

    def map(self, fn):
        out = Jet()
        for (n, m, j), A in self.items():
            out.add((n, m, j), fn(m, A))
        return out

    def T(self):
        return self.map(lambda m, A: A.transpose())

    def tr(self):
        return self.map(lambda m, A: (A[0, 0] + A[1, 1] + A[2, 2]) * I)

    def dp(self):
        return Jet(((n, m, j - 1), j * A) for (n, m, j), A in self.items() if j)

    def cof(self):
        # adj(A)^T via Cayley-Hamilton
        a = self.tr()
        sq = self * self
        return (sq - a * self + R(1, 2) * (a * a - sq.tr())).T()


one = Jet({(0, 0, 0): I})
p = one + Jet({(0, 0, 1): I})


def zero():
    return {f: Jet() for f, b in fields}


def plus(*args):
    out = zero()
    for a in args:
        for f, t in a.items():
            out[f] = out[f] + t
    return out


def scale(a, u):
    return {k: a * v for k, v in u.items()}


def gradient(U, lam, mu):
    # Trace-pairing gradient of tr(X)*(lambda det U + mu J^2)
    sq = U * U
    J = sq.tr()
    det = R(1, 3) * (sq * U).tr()
    return (
        (-2 * lam) * det
        + (-3 * mu) * (J * J)
        + (12 * mu) * (J * U)
        + (3 * lam) * (sq - R(1, 3) * J)
    )


def equations(u, lam=0, mu=0, k=(0, 0, 1), bianchi=False):
    # F = N exp(i sigma phi) Sigma, N = -I + C.  H = I + L, real
    # coframe on the spatial slices in units of a. Electrics divided by
    # i sigma a^2, magnetic components by a^2. psi = i phi.
    H = one + u["L"]
    b0 = H.cof()
    xyz = M([list(k)])
    K = hat(*k)

    def curl(B):
        return B.map(lambda m, A: m * (K * A))

    def div(B):
        return B.map(lambda m, A: m * hat(*(xyz * A).entries()))

    def grad(v):
        return v.map(lambda m, A: m * (xyz.transpose() * M([vee(A)])))

    rows = []
    for s in sig:
        q = one + u["q" + str(s)]  # spatial A/(i sigma a)
        v = u["v" + str(s)]  # cross matrix for A_eta/a
        C = u["C" + str(s)]
        N = C - one
        x = s * u["psi"]
        phase = one + x + R(1, 2) * (x * x) + R(1, 6) * (x * x * x)
        Fmag = -q.cof() - s * (p * curl(q))
        Fel = q - p * q.dp() - s * (p * grad(v)) - q * v
        B = b0 * phase
        D = -(H * phase)
        rows.extend([Fmag - B * N, Fel - D * N])
        # X modulo scale is N^2. Compute U by formal division at I.
        W = one
        if order > 1 and (lam or mu):
            X = N * N
            t = R(1, 3) * X.tr() - one
            U = X * (one - t + t * t - t * t * t) - one
            dP = gradient(U, lam, mu)
            W = one + R(1, 2) * (dP * N)
        # d_A[(I-f_X/2)F]=0, using the exact Einstein derivative and
        # Bianchi. Electric D and spatial B already contain the phase.
        B = B * W
        D = D * W
        if bianchi:
            B, D = Fmag, Fel
        gauss = s * (p * div(B)) + B.T() * q - q.T() * B
        evol = 2 * B - p * B.dp() - B * v + s * (p * curl(D)) + (q + D).cof() - q.cof() - D.cof()
        rows.extend([gauss, evol])
    return rows


def flat(rows, n, m, j):
    out = []
    for i, A in enumerate(rows):
        a = A.get((n, m, j), Z)
        out += vee(a) if i % 4 == 2 else a.entries()
    assert len(out) == 60
    return out


def vector(rows, n, m, d):
    return [x for j in range(d) for x in flat(rows, n, m, j)]


def unpack(v, n, m, d):
    u = zero()
    for j in range(d + 1):
        for i, (f, A) in enumerate(variables):
            x = v[j * width + i]
            if x:
                u[f].add((n, m, j), x * A)
    return u


def op(k, d, first=False):
    # Generate the actual linearized columns from the same unexpanded
    # curvature and closure equations. The symbol has form A+pB+p D d/dp.
    # A time-linear input gives D+(A+B+D)h+B h^2.
    global order, depth
    order, depth = 1, 3
    assert all(not x for x in equations(zero(), k=k))
    mat = M(d * 60, (d + 1) * width)
    for i, (f, A) in enumerate(variables):
        u = zero()
        u[f][1, 1, 1] = A
        eq = equations(u, k=k)
        D, Z1, B = (flat(eq, 1, 1, l) for l in range(3))
        for j in range(d + 1):
            for r in range(60):
                if j > 0 and D[r]:
                    mat[60 * (j - 1) + r, width * j + i] = j * D[r]
                if j < d:
                    mat[60 * j + r, width * j + i] = Z1[r] + (j - 1) * D[r]
                if j + 1 < d and B[r]:
                    mat[60 * (j + 1) + r, width * j + i] = B[r]
    # Initial Fourier gauge on L for each nonzero frequency. This spends
    # a time shift and three spatial coordinate changes. No k=0 restriction.
    extras = []
    if any(k):
        for r in range(4):
            extras.append(
                [
                    (
                        (
                            (A * M([list(k)]).transpose())[r, 0]
                            if r < 3
                            else sum(A[b, b] for b in range(3))
                        )
                        if f == "L"
                        else 0
                    )
                    for f, A in variables
                ]
                + [0] * (width * d)
            )
    if first:
        # Prescribed C1=-V/2, so other modes have zero C1.
        for j in range(d + 1):
            for i, (f, A) in enumerate(variables):
                if f.startswith("C"):
                    row = [0] * (width * (d + 1))
                    row[width * j + i] = 1
                    extras.append(row)
    return M(mat.table() + extras)


def solve(A, forcing, n, m, d, margin, show=""):
    size = A.ncols()
    assert size == width * (d + 1)
    fs = [f + [0] * (A.nrows() - len(f)) for f in forcing]
    columns = A.table()
    for j, col in enumerate(columns):
        col.extend(f[j] for f in fs)
    red, rank = M(columns).rref()
    lines = red.table()[:rank]
    piv = [next(j for j, v in enumerate(row) if v) for row in lines]
    used = [(i, r) for i, r in zip(piv, lines) if i < size]
    tests = [r[size:] for r in lines[len(used) :]]
    # Recover solutions to A u + forcing = 0. Rows with pivots in
    # the added columns are the compatibility tests on that forcing.
    free = []
    for j in range(size):
        if j in piv:
            continue
        v = [0] * size
        v[j] = 1
        for i, r in used:
            v[i] = -r[j]
        if any(v[: (d + 1 - margin) * width]):
            free.append(unpack(v, n, m, d))
    particular = []
    for b in range(len(fs)):
        v = [0] * size
        for i, r in used:
            v[i] = -r[size + b]
        particular.append(unpack(v, n, m, d))
    if show:
        print(
            show,
            "rows",
            A.nrows(),
            "cols",
            size,
            "rank",
            len(used),
            "free jets affecting retained orders",
            len(free),
            "tests",
            tests,
            flush=True,
        )
    return particular, free, tests


def cut(u, jmax):
    return {f: Jet((k, A) for k, A in a.items() if k[2] <= jmax) for f, a in u.items()}


def span_signature(us):
    return [
        [
            (f, [str(x) for x in a.get((1, 0, 0), Z).entries()])
            for f, a in u.items()
            if (1, 0, 0) in a and f in ("L", "psi")
        ]
        for u in us
    ]


d1 = 8
d2 = 6
d3 = 4


def controls():
    global order, depth
    # Arbitrary spin connection jets with no field equation imposed.
    # The closure of the curvature itself must vanish off shell.
    order, depth = 3, 5
    z = zero()
    for e in sig:
        for j in range(depth + 1):
            for m in (-1, 1):
                z["q" + str(e)][1, m, j] = M(
                    3, 3, [(-1) ** l * (l * l + e * j + l * m + j * m) for l in range(9)]
                )
                z["v" + str(e)][1, m, j] = hat(m + j, 2 * e - j, j * m + 3)
    rows = equations(z, k=(1, -2, 3), bianchi=True)
    for i in (2, 3, 6, 7):
        assert all(j >= depth for _, _, j in rows[i])
    assert all(rows[i] for i in (0, 1, 4, 5))
    print("Off-shell curvature Bianchi identity passed in both sectors.")

    # Differentiate the density on an arbitrary symmetric matrix using
    # the full determinant, rather than tr(U^3)/3, and all six directions.
    for X in (M([[4, 2, 1], [2, 1, -1], [1, -1, 3]]), M([[1, 1, 2], [1, -2, -3], [2, -3, 6]])):
        trace = lambda A: sum(A[i, i] for i in range(3))
        tau = trace(X)
        U = (3 / tau) * X - I
        J = trace(U * U)
        for lam, mu in ((1, 0), (0, 1), (-3, 5)):
            val = lam * U.det() + mu * J**2
            response = gradient(Jet({(0, 0, 0): U}), lam, mu)[0, 0, 0]
            assert trace(X * response) == tau * val
            for H in sym:
                dU = (3 / tau) * H - (3 * trace(H) / tau**2) * X
                # Odd part of the determinant along H is linear plus cubic.
                ddet = ((U + dU).det() - (U - dU).det()) / 2 - dU.det()
                df = trace(H) * val + tau * (lam * ddet + 4 * mu * J * trace(U * dU))
                assert trace(H * response) == df
    print("Euler identity and 36 exact symmetric directional derivatives passed.")


def first_system():
    global order, depth
    # complexified real phasors. Transverse pair and all longitudinal
    # harmonics in the stated band, including negative partners.
    for x, z in product((-1, 0, 1), range(-3, 4)):
        if not x and not z:
            continue
        k = (x, 0, z)
        A = op(k, d1, True)
        order, depth = 1, d1
        fixed = zero()
        if x == 0 and abs(z) == 1:
            c = Jet(
                {(0, 0, j): R((-1) ** (j // 2), factorial(j)) * I for j in range(0, d1 + 1, 2)}
            )
            s = Jet(
                {
                    (0, 0, j): R((-1) ** ((j - 1) // 2), factorial(j)) * I
                    for j in range(1, d1 + 1, 2)
                }
            )
            for e in sig:
                fixed["C" + str(e)] = (
                    p * p * p * (c * Jet({(1, 1, 0): -P}) + s * Jet({(1, 1, 0): e * z * Q}))
                )
        rhs = vector(equations(fixed, k=k), 1, 1, d1)
        part, free, tests = solve(A, [rhs], 1, 1, d1, 2, "linear " + str(k))
        assert not tests and not free, (k, tests, len(free))
        result = plus(fixed, part[0])
        assert not any(vector(equations(result, k=k), 1, 1, d1))
        if k == (0, 0, 1):
            seed = cut(result, d2)
        if k == (0, 0, -1):
            negative = {
                f: Jet(((n, -m, j), A) for (n, m, j), A in a.items())
                for f, a in cut(result, d2).items()
            }
    A = op((0, 0, 0), d1, True)
    _, free, tests = solve(A, [], 1, 0, d1, 2, "linear zero mode")
    assert not tests
    uniform = [cut(u, d2) for u in free]
    print("linear uniform initial values", span_signature(uniform))
    return seed, negative, uniform


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def coeff(u, n, z, d, L=0, MU=0):
    global order, depth
    order, depth = n, d
    return vector(equations(u, L, MU), n, z, d)


def second_system(seed, uniform):
    # Uniform metric coefficients and phase, including the nondiagonal
    # shear, are obtained by elimination. Ask which combinations can
    # actually be completed in the +1 sector at degree two.
    A = op((0, 0, 1), d2)
    forces = [coeff(plus(seed, u), 2, 1, d2) for u in uniform]
    _, _, test = solve(A, forces, 2, 1, d2, 2, "degree 2, z=1 (uniform modes)")
    assert len(uniform) == 7 and test == [[0] * 6 + [1]]
    strains = uniform[:6]
    assert all(not U["psi"] and all(not j for n, z, j in U["L"]) for U in strains)
    # z=2 receives +1,+1 only. Since mu contributes at third order
    # the source here is affine in lambda. Retain every homogeneous jet.
    A = op((0, 0, 2), d2)
    base = coeff(seed, 2, 2, d2)
    slope = sub(coeff(seed, 2, 2, d2, 1), base)
    assert any(base) and any(slope)
    part, free2, test = solve(A, [base, slope], 2, 2, d2, 2, "degree 2, z=2 (Einstein,lambda)")
    assert not test
    trial = plus(seed, part[0], scale(3, part[1]), *[scale(i + 1, u) for i, u in enumerate(free2)])
    assert not any(coeff(trial, 2, 2, d2, 3, -2))
    A = op((0, 0, 3), d2)
    _, free3, test = solve(A, [], 2, 3, d2, 2, "degree 2, z=3")
    assert not test
    # The omitted band edge in the original run can enter via -1+4.
    A = op((0, 0, 4), d2)
    _, free4, test = solve(A, [], 2, 4, d2, 2, "degree 2, z=4")
    assert not test
    assert len(free2) == len(free3) == len(free4) == 4
    return strains, [[cut(u, d3) for u in group] for group in (part, free2, free3, free4)]


def cubic_system(seed, negative, strains, part, free2, free3, free4):
    # All longitudinal harmonics through 3 and one transverse pair
    # were included at first order. Every first-order transverse
    # coefficient is now zero. No second-order transverse coefficient
    # can reach (0,0,3) through a product at degree three. The only
    # sources here are 1+1+1, 1+2, 0+3, and optionally -1+4.
    A = op((0, 0, 3), d3)
    print("Including free second-order mode 4:", bool(free4))
    if free4:
        seed = plus(seed, negative)

    def source(L=0, MU=0):
        return coeff(plus(seed, part[0], scale(L, part[1])), 3, 3, d3, L, MU)

    base = source()
    mu = sub(source(0, 1), base)
    pos = sub(source(1), base)
    neg = sub(source(-1), base)
    lam = [(a - b) / 2 for a, b in zip(pos, neg)]
    quad = [(a + b) / 2 for a, b in zip(pos, neg)]
    # Treat all products of otherwise free constants with one another
    # and with lambda as independent. This makes cancellation easier.
    nuisance = []
    for u in free2 + free4:
        a = coeff(plus(seed, u), 3, 3, d3)
        b = coeff(plus(seed, u), 3, 3, d3, 1)
        origin = coeff(seed, 3, 3, d3)
        U = sub(a, origin)
        V = sub(sub(b, coeff(seed, 3, 3, d3, 1)), U)
        nuisance.extend([U, V])
    for g, w in product(strains, free3):
        nuisance.append(coeff(plus(g, w), 3, 3, d3))
    # Validate coefficient interpolation on a combined signed injection.
    L, MU = -3, 5
    direct = coeff(
        plus(
            seed,
            part[0],
            scale(L, part[1]),
            *[scale(j + 1, g) for j, g in enumerate(strains)],
            *[scale(j + 2, u) for j, u in enumerate(free2 + free4)],
            *[scale(-2 - j, w) for j, w in enumerate(free3)]
        ),
        3,
        3,
        d3,
        L,
        MU,
    )
    coeffs = [c for j in range(len(free2 + free4)) for c in (j + 2, L * (j + 2))]
    coeffs.extend((j + 1) * (-2 - i) for j, i in product(range(len(strains)), range(len(free3))))
    Fs = nuisance + [base, mu, lam, quad]
    weights = coeffs + [1, MU, L, L**2]
    assert len(Fs) == len(weights) and all(weights)
    assert direct == [sum(x * y for x, y in zip(row, weights)) for row in zip(*Fs)]
    print(
        "Combined source injection passed. Nuisance products",
        len(nuisance),
        "nonzero columns",
        sum(any(u) for u in nuisance),
        flush=True,
    )
    # First eliminate all freely variable cubic fields, then the relaxed
    # product columns. Read the remaining constraints on [1,mu,L,L^2].
    _, _, tests = solve(A, Fs, 3, 3, d3, 1)
    b = len(nuisance)
    reduced = [row[b:] for row in tests if not any(row[:b])]
    print("Cubic system rows", A.nrows(), "cols", A.ncols(), "rank", A.rank())
    print("Independent constraints before relaxing products", len(tests))
    print("After eliminating products, columns [Einstein,mu,lambda,lambda^2]", reduced)
    print("Pre-elimination constraints with zero-based nonzero columns:")
    for row in tests:
        print([(i, str(x)) for i, x in enumerate(row) if x])
    compatible = not any(row[b] for row in tests)
    print("Einstein source column", b, "solvable with zero nuisance:", compatible)
    assert compatible
    # Verify an actual solution in the retained Einstein sector.
    particular, _, constraints = solve(A, [base], 3, 3, d3, 1)
    assert not constraints
    residual = coeff(plus(seed, part[0], particular[0]), 3, 3, d3)
    assert not any(residual)
    print("Einstein cubic solution substituted into original rows: zero residual.")
    assert reduced == [[0, 1, 0, R(-1, 4)], [0, 0, 1, 0]]
    return reduced


if __name__ == "__main__":
    controls()
    seed, negative, uniform = first_system()
    strains, (part, free2, free3, free4) = second_system(seed, uniform)
    for edge in ([], free4):
        cubic_system(seed, negative, strains, part, free2, free3, edge)
