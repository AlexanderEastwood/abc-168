"""Exact checks for the pure quantum label bound."""
from itertools import product

if not __debug__:
    raise RuntimeError("Run without optimization.")


def record(u, v):
    triple = (u*v % 7, 4*(v*v-u*u) % 7, 4*(v*v+u*u) % 7)
    if u % 7:
        axis = (1, v*pow(u, -1, 49) % 49)
    else:
        axis = (u*pow(v, -1, 49) % 49, 1)
    return triple, axis


def direction(u, v):
    # Use 7 for infinity.
    return v*pow(u, -1, 7) % 7 if u % 7 else 7


def apply(M, x):
    a, b, c, d = M
    u, v = x
    return (a*u+b*v) % 49, (c*u+d*v) % 49


A = (1, 0, 2, 1)
S = (0, 1, 1, 0)
D = (-1, 0, 0, 1)
H = (pow(2, -1, 49), 0, 0, 2)
rows = {}
example = {}
for x in product(range(49), repeat=2):
    u, v = x
    if u % 7 == v % 7 == 0:
        continue
    key = record(*x)
    example.setdefault(key, x)
    out = tuple(record(*apply(M, x)) for M in (A, S, D, H))
    row = (direction(*x), out)
    assert rows.setdefault(key, row) == row
    # HA=A^4H and DA=A^{-1}D.
    assert apply(H, apply(A, x)) == apply((1, 0, 8, 1), apply(H, x))
    assert apply(D, apply(A, x)) == apply((1, 0, -2, 1), apply(D, x))
    assert apply((1, 0, 2*49, 1), x) == x
assert len(rows) == 168
for j in range(4):
    assert len({r[1][j] for r in rows.values()}) == 168
axes = {record(0, c) for c in range(49) if c % 7}
assert len(axes) == 3
r = record(0, 1)
cycle = set()
for _ in range(3):
    cycle.add(r)
    _, (ra, rs, rd, r) = rows[r]
    assert ra == rd and rd in axes and rs not in axes
assert cycle == axes and r == record(0, 1)
print("168 records, shear conjugations and the 3-cycle of second-axis scales verified")

# Lift every transverse ordered pair from axis records by a single SL_2 matrix.
count = 0
for r, s in product(rows, repeat=2):
    if rows[r][0] == rows[s][0]:
        continue
    a, c = example[r]
    b, d = example[s]
    det = (a*d-b*c) % 49
    t = pow(det, -1, 49)
    M = (a, t*b, c, t*d)
    assert (M[0]*M[3]-M[1]*M[2]) % 49 == 1
    assert record(*apply(M, (1, 0))) == r
    assert record(*apply(M, (0, det))) == s
    count += 1
assert count == 168*147
print("Orthogonality transfer checked on", count, "ordered pairs of distinct directions")

# Simulate exponent permutations of all 49th roots without floating point.
for e in range(1, 49):
    orbit = {e}
    while True:
        larger = orbit | {-a % 49 for a in orbit} | {4*a % 49 for a in orbit}
        if larger == orbit:
            break
        orbit = larger
    assert len(orbit) == (6 if e % 7 == 0 else 42)
    assert 0 not in orbit
    assert all(a != -a % 49 for a in orbit)
print("Nonidentity roots have orbit sizes 6 and 42 under inversion and fourth powers")

# A signed permutation on eight basis rays. Each entry gives (new ray, sign).
dirs = range(8)
U = {t: ((t+2) % 7 if t != 7 else 7, 1) for t in dirs}
V = {t: (7-t if t in (0, 7) else pow(t, -1, 7),
         1 if t in (0, 1, 2, 4, 7) else -1) for t in dirs}
W = {t: ((-t) % 7 if t != 7 else 7, 1 if t == 7 else -1) for t in dirs}
for t, (ra, rs, rd, _) in rows.values():
    assert (U[t][0], V[t][0], W[t][0]) == (rows[ra][0], rows[rs][0], rows[rd][0])


def act(x, steps):
    sign = 1
    for j, op in steps:
        t, factor = op[x[j]]
        x = x[:j]+(t,)+x[j+1:]
        sign *= factor
    return x, sign


for n in range(1, 4):
    for x in product(dirs, repeat=n):
        for j in range(n):
            u, v, w = (j, U), (j, V), (j, W)
            for steps in ((v, v), (w, w), (u, w, u, w)):
                assert act(x, steps) == (x, 1)
            assert act(x, (v, w, v, w)) == (x, -1)
            for k in range(j):
                for first, second in product((U, V, W), repeat=2):
                    pair = ((j, first), (k, second))
                    assert act(x, pair) == act(x, pair[::-1])
print("Signed basis construction and independent moves checked through 3 slots")

# For every pair, some conjugate of W distinguishes the two basis rays.
seen = {(0, 7)}
todo = list(seen)
while todo:
    t, u = todo.pop()
    for op in (U, V, W):
        pair = (op[t][0], op[u][0])
        if pair not in seen:
            seen.add(pair)
            todo.append(pair)
assert seen == {(t, u) for t, u in product(dirs, repeat=2) if t != u}
assert W[0] == (0, -1) and W[7] == (7, 1)
print("All 56 ordered pairs of basis directions admit separation by a conjugate")
