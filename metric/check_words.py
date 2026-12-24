"""Exact checks of the index-one and index-two encodings and their overlaps."""
from collections import Counter
from itertools import product
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"arithmetic"))
from returns import mm, mv, spinors, triple, line, system

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

I = ((1, 0), (0, 1))
T = ((3, 8), (1, 3))
letters = dict(A=((1, 1), (0, 1)), B=((1, 1), (2, 1)), C=((1, 0), (2, 1)))
rows = [
    ("BB",  ((0, 2), (1,  0)), (-2,  0,  1)),
    ("BB",  ((1, 2), (1,  4)), ( 2,  0, -1)),
    ("AAC", ((0, 2), (1, -2)), (-1,  2,  1)),
    ("ACA", ((-1,4), (1, -2)), (-1,  0,  2)),
    ("CAA", ((0, 2), (1,  2)), (-1, -2,  1)),
    ("ACC", ((0, 1), (1, -2)), (-4,  4,  1)),
    ("CAC", ((0, 1), (1,  0)), (-8,  0,  1)),
    ("CCA", ((0, 1), (1,  2)), (-4, -4,  1)),
]


def det(M):
    (a, b), (c, d) = M
    return a*d-b*c


def word(w):
    W = I
    for l in w:
        W = mm(W, letters[l])
    return W


def uv(v):
    x, y = v
    return y, y+2*x


def record(v, d, n):
    return triple(uv(v), d), line(uv(v), n)


def orbit(S, s, r):
    d, n = 7**s, 7**r
    v = (1, 0)
    points = set()
    for _ in range(3*7**(r-1)):
        points.add(record(mv(S, v, n), d, n))
        v = mv(T, v, n)
    assert v == (1, 0) and len(points) == 3*7**(r-1)
    return points


for v in [(1, 0), (0, 1)]:
    assert tuple(uv(mv(M, v)) for M in letters.values()) == spinors(uv(v))

# Independent short-word check. The trace monotonicity proof handles arbitrary length.
found = set()
for k in range(1, 9):
    for w in product(letters, repeat=k):
        W = word(w)
        if W[0][0]+W[1][1] == 6 and det(W) == 1:
            found.add("".join(w))
assert found == {w for w, _, _ in rows}
for i, (w, S, (a, b, c)) in enumerate(rows, 1):
    W = word(w)
    assert mm(S, T) == mm(W, S)
    assert abs(det(S)) == (2 if i <= 5 else 1)
    assert mv(W, (0, 1), 2) == (int(i > 5), 1)
    assert S[1][0] % 2 == 1
    if i <= 5:
        assert all(z[1] % 2 == 0 for z in S)
        ambient = tuple((l, h//2) for l, h in S)
        other = mm(ambient, ((1, 2), (1, 1)))
        assert other[1][0] % 2 == (i <= 2)
        if i == 1:
            assert mm(other, ((1, 0), (0, 2))) == rows[1][1]
    v = (1, 0)
    for _ in range(40):
        v = mv(T, v)
        x, y = mv(S, v)
        assert min(x, y) > 0 and y % 2 and gcd(x, y) == 1
        assert a*x*x+b*x*y+c*y*y == 1
    print(i, w, "index", abs(det(S)), "first (x,y)", mv(S, (3, 1)))

for x, y, group in [(0, 1, [1, 3, 5, 6, 7, 8]), (1, 1, [2, 4, 6]), (1, -1, [2, 4, 8])]:
    gradients = {}
    for i, (_, S, (a, b, c)) in enumerate(rows, 1):
        assert (record((x, y), 7, 7) in orbit(S, 1, 1)) == (i in group)
        if i in group:
            assert a*x*x+b*x*y+c*y*y == 1
            grad = (2*a*x+b*y, b*x+2*c*y)
            for h, other in gradients.items():
                assert (det((other, grad)) % 7 == 0) == ((h, i) == (1, 7))
            gradients[i] = grad

for s, r in [(1, 1), (1, 2), (1, 4), (2, 2), (2, 3), (3, 3), (4, 4), (5, 5)]:
    counts = Counter(p for _, S, _ in rows for p in orbit(S, s, r))
    lifts = 7**(r-s)
    n = lifts*(24*7**(s-1)-8-7**(s//2))
    assert len(counts) == n
    multiplicities = Counter(counts.values())
    assert multiplicities[6] == lifts and multiplicities[3] == 2*lifts
    assert multiplicities[2] == (7**(s//2)-1)*lifts
    assert set(multiplicities) <= {1, 2, 3, 6}
    if (s, r) == (1, 2):
        all_states = set(system(7, 49)[0])
        assert set(counts) < all_states and len(all_states-set(counts)) == 63
    print("s", s, "r", r, "covered", n, "of", 24*7**(s+r-2))
print("PASS words, parity, quadratic forms, gradients and orbit multiplicities")
