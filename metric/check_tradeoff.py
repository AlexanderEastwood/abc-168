"""Balanced 8-by-8 tables with PGL(2,7)^2 orbit smaller than 4224."""

from collections import Counter, defaultdict
from itertools import combinations, product, permutations
from math import gcd, ceil
from fractions import Fraction as Fr

points = range(8)


def projective(a, b, c, d):
    for x in points:
        u, v = (a, c) if x == 7 else (a * x + b, c * x + d)
        yield u * pow(v, -1, 7) % 7 if v % 7 else 7


G = {
    tuple(projective(a, b, c, d))
    for a, b, c, d in product(range(7), repeat=4)
    if (a * d - b * c) % 7
}
assert len(G) == 336
assert 336**2 // 4224 == 26 and 336**2 % 27
assert [n for n in range(28, 337) if 336 % n == 0 and n % 7] == [48]


def canonical(x):
    names = {}
    return tuple(names.setdefault(i, len(names)) for i in x)


def partitions(x=(0,)):
    if len(x) == 8:
        yield x
    else:
        for i in range(max(x) + 2):
            yield from partitions(x + (i,))


# One representative per partition orbit. H is the induced block permutation
# group and K is the order of the kernel of the action on blocks.
seen, H, K = set(), {}, {}
for x in partitions():
    if x in seen:
        continue
    labelled = {tuple(x[i] for i in g) for g in G}
    seen.update(map(canonical, labelled))
    K[x] = 336 // len(labelled)
    H[x] = {
        tuple(y[x.index(i)] for i in range(max(x) + 1))
        for y in labelled
        if canonical(y) == x
    }
assert len(seen) == 4140


def tables():
    for s, t in product(H, repeat=2):
        a, b = max(s) + 1, max(t) + 1
        if not a <= b <= 2**a or a == 8:
            continue
        kernel = K[s] * K[t]
        if kernel * gcd(len(H[s]), len(H[t])) < 28:
            continue
        assert a <= 4 and b <= 4
        # B lists distinct columns of the reduced table.
        for B in permutations(product((-1, 1), repeat=a), b):
            if len(set(zip(*B))) != a:
                continue
            x = tuple(B[j][i] for i, j in product(s, t))
            if sum(x):
                continue
            images = {
                tuple(tuple(B[j][i] for i in r) for j in c)
                for r, c in product(H[s], H[t])
            }
            if B != min(images):
                continue
            order = kernel * len(H[s]) * len(H[t]) // len(images)
            if order < 28:
                continue
            size = 336**2 // order
            yield x, size
            if a < b:
                yield tuple(B[j][i] for j, i in product(t, s)), size


reps, sizes = map(list, zip(*tables()))
print("Partition orbits", len(H))
print("Balanced table orbits", len(reps))
print("Orbit size, count", sorted(Counter(sizes).items()))


# Character and fiber bounds
G = sorted(G)
P = tuple(range(8))
H = [g for g in G if g[7] == 7]
N = [g for g in H if (g[1] - g[0]) % 7 == 1]


def sign(g):
    return (-1) ** sum(g[i] > g[j] for i, j in combinations(P, 2))


# find 28,42 eigenspace characters on complement pairs
sets = {frozenset(frozenset(g[i] for i in z) for g in G) for z in combinations(P, 4)}
assert set(map(len, sets)) == {28, 42} and len(sets) == 2
assert all(
    sign(tuple(projective(*m))) == v
    for m, v in [((1, 2, 0, 1), 1), ((2, 1, 1, 0), -1), ((2, -1, 1, 0), 1)]
)


def characters(g):
    A = 1
    B = sign(g)
    S = sum(i == j for i, j in enumerate(g)) - 1
    T = B * S
    out = []
    for orbit in sorted(sets, key=len):
        f = d = 0
        for z in orbit:
            u = frozenset(g[i] for i in z)
            f += u == z
            d += not (u & z)
        out.extend([(f + d) // 2, (f - d) // 2])
    E = out[0] - A - B
    Y = out[2] - A - E
    F = out[3] - S - Y
    assert out[1] == S + T
    return (A, B, E, F, Y, S, T)


C = {g: characters(g) for g in G}


def dot(gp, i, j):
    return Fr(sum(C[g][i] * C[g][j] for g in gp), len(gp))


assert len(H) == 42 and len(N) == 7
assert C[P] == (1, 1, 12, 6, 8, 7, 7)
for i, j in product(range(7), repeat=2):
    assert dot(G, i, j) == (1 + (i == 2)) * (i == j)
for g in H:
    slope = (g[1] - g[0]) % 7
    delta = 1 if slope in (1, 2, 4) else -1
    packet = sum(i == g[i] for i in range(7)) - 1
    cubic_pair = 2 if slope in (1, 6) else -1
    assert C[g] == (
        1,
        delta,
        2 * packet,
        packet,
        packet + cubic_pair,
        1 + packet,
        delta + packet,
    )
print("Seven orthogonal characters and all affine restrictions checked")


# Match row and column permutations taking the table to a common image.
# Inverting the column permutation does not change its real character.
def check(x, n):
    # rows as bitstrings and columns by permuting bits
    vals = defaultdict(list)
    row = tuple(tuple(x[i : i + 8]) for i in range(0, 64, 8))
    for g in G:
        vals[tuple(row[i] for i in g)].append(g)
    Stab = [
        (g, h) for h in G for g in vals[tuple(tuple(r[h[i]] for i in P) for r in row)]
    ]
    assert len(Stab) * n == 336**2

    def m(i, j):
        order = len(Stab)
        num = sum(C[g][i] * C[h][j] for g, h in Stab)
        assert num % order == 0
        return Fr(num, order * (1 + (i == 2)) * (1 + (j == 2)))

    return [[m(i, j) for j in range(7)] for i in range(7)]


R = reps
n = sizes
M = [check(x, v) for x, v in zip(R, n)]
r = [sum(sum(t[i : i + 8]) ** 2 for i in range(0, 64, 8)) for t in R]
c = [sum(sum(t[i::8]) ** 2 for i in range(8)) for t in R]
I = range(len(n))
L = [k for k in I if 9 * (r[k] + c[k]) <= 1024]
T = {
    tuple(sorted({k, i, j}))
    for k in L
    for i in I
    if r[i]
    for j in I
    if c[j]
    if sum(n[z] for z in {k, i, j}) < 4224
}
assert len(L) == 9 and len(T) == 5163
print("Small row and column moment sum:", len(L), "orbits. Witness sets:", len(T))


# T includes redundant witnesses even when the first orbit suffices for a moment.
def optimize(t):
    # Collapse the two six-dimensional categories to their maximum demand.
    # A, B, D and either cubic line have respective dimensions 1,1,6,1.
    cm = lambda i, j: ceil(sum(M[k][i][j] for k in t))
    d = [(0,), (1,), (2, 3), (4,)]
    x = [[max(cm(i, j) for i in ii for j in jj) for jj in d] for ii in d]
    w = [1, 1, 6, 1]
    # Use existing six-dimensional packets before adding cubic lines.
    for i in range(4):
        x[i][3] = max(0, x[i][3] - x[i][2])
        x[3][i] = max(0, x[3][i] - x[2][i])
    x[3][3] = max(0, x[3][3] - x[2][2])
    load = sum(w[i] * w[j] * x[i][j] for i, j in product(range(4), repeat=2))
    covers = [(0,), (1,), (2,), (2,), (2, 3), (0, 2), (1, 2)]
    deficit = max(
        cm(i, j) - sum(x[u][v] for u in covers[i] for v in covers[j])
        for i, j in product(range(7), repeat=2)
    )
    return load, deficit


out = sorted((sum(n[k] for k in t), *optimize(t), t) for t in T)
print("global min", min(row[1] for row in out))
frontier = []
for s, d, e, t in out:
    if not frontier or d < frontier[-1][1]:
        frontier.append((s, d))
assert frontier == [(448, 80), (462, 79), (476, 78), (644, 72), (658, 71), (938, 66)]
print("Lower frontier, occupied and total", [(s, 64 * d) for s, d in frontier])
assert len(T) == 5163
assert min(d for s, d, e, t in out) == 66
assert all(s % 7 == 0 for s in n) and 4224 % 7 != 0
assert len([1 for s, d, e, t in out if d == 66]) == 16
assert all(
    {n[i] for i in t} <= {28, 42, 224, 336, 882} and 882 in [n[i] for i in t] and e == 0
    for s, d, e, t in out
    if d == 66
)
for k in I:
    if n[k] in (28, 42, 224, 336, 392, 588, 882):
        x = R[k]
        assert all(
            x[8 * i + j] == x[0] * x[8 * i] * x[j] for i, j in product(P, repeat=2)
        )
        signs = (abs(sum(x[:8])), abs(sum(x[::8])))
        assert tuple(sorted(signs)) == (
            (0, 8) if n[k] in (28, 42) else (0, 6) if n[k] in (224, 336) else (0, 0)
        )
print("All lower bounds and sign product checks passed")


# The coordinates below are the trivial, determinant, point complement,
# its twist, both sixes together, remaining six, and common eight.
A, B, S, T, E, F, Y = [tuple(int(i == j) for i in range(7)) for j in range(7)]


def direct(*vs):
    return tuple(map(sum, zip(*vs)))


def tensor(x, y):
    return tuple(i * j for i in x for j in y)


# Available summands from Ind A, Ind B, Ind D and Ind J.
ind = direct(A, S), direct(B, T), direct(S, T, E, F, Y), Y
even = {28: direct(A, B, E), 42: direct(A, E, Y)}
odd = {28: direct(S, T), 42: direct(S, F, Y)}
dims = (1, 1, 7, 7, 12, 6, 8)
for n, r, a, b, c, d, x, y, z, w, j in [
    (448, 80, 28, 28, 28, 28, 2, 2, 1, 1, 0),
    (462, 79, 28, 42, 28, 28, 1, 2, 1, 1, 0),
    (476, 78, 42, 42, 28, 28, 1, 1, 1, 1, 0),
    (644, 72, 28, 28, 42, 28, 2, 1, 0, 1, 0),
    (658, 71, 28, 42, 42, 28, 1, 1, 0, 1, 0),
    (938, 66, 28, 28, 42, 42, 1, 1, 0, 0, 1),
]:
    need = direct(
        tensor(direct(even[a], odd[a]), A),
        tensor(A, direct(even[b], odd[b])),
        tensor(even[c], even[d]),
        tensor(odd[c], odd[d]),
    )
    parts = [
        (0, 0, 3),
        (0, 2, 2),
        (2, 0, 2),
        (2, 2, 1),
        (0, 1, x),
        (1, 0, y),
        (1, 1, z),
        (1, 2, z),
        (2, 1, w),
        (3, 3, j),
    ]
    have = direct(*(tensor(ind[p], ind[q]) for p, q, m in parts for _ in range(m)))
    assert (
        n == a + b + c * d // 2 == sum(m * l for m, l in zip(need, tensor(dims, dims)))
    )
    assert r == sum(m * 6 ** ((p == 2) + (q == 2)) for p, q, m in parts)
    assert all(i <= k for i, k in zip(need, have))
    print("Occupied, rank and total dimension", n, r, 64 * r)
