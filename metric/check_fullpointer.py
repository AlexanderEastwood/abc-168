"""Orbit and representation checks for the full eight-answer pointer dimension."""

from itertools import combinations, product


def permutation(a, b, c, d):
    for x in range(8):
        u, v = (a, c) if x == 7 else (a * x + b, c * x + d)
        yield u * pow(v, -1, 7) % 7 if v % 7 else 7


def image(g, t):
    return tuple(sorted(g[i] for i in t))


G = {}
for a, b, c, d in product(range(7), repeat=4):
    det = (a * d - b * c) % 7
    if det:
        g = tuple(permutation(a, b, c, d))
        sign = 1 if det in (1, 2, 4) else -1
        assert G.setdefault(g, sign) == sign
H = {g for g in G if g[7] == 7}
N = {g for g in H if (g[1] - g[0]) % 7 == 1}
assert (len(G), len(H), len(N)) == (336, 42, 7)
assert {G[g] for g in H} == {-1, 1} and {G[g] for g in N} == {1}
orbits = {frozenset(image(g, t) for g in G) for t in combinations(range(8), 4)}
assert sorted(map(len, orbits)) == [28, 42]


def avg(group, f):
    s = sum(f(g) for g in group)
    assert s % len(group) == 0
    return s // len(group)


p = {g: sum(i == j for i, j in enumerate(g)) for g in G}
assert avg(N, p.get) == 2
print("size, N-fixed, H-fixed, endomorphisms, rank bound if N trivial, needed")
for X in sorted(orbits, key=len):
    w = {g: sum(image(g, t) == t for t in X) for g in G}
    n, h = avg(N, w.get), avg(H, w.get)
    end = avg(G, lambda g: w[g] ** 2)
    assert (n, h, end) == {28: (4, 2, 6), 42: (6, 2, 9)}[len(X)]
    assert 8 * (n - 2) < len(X) - 8
    print(len(X), n, h, end, 8 * (n - 2), len(X) - 8)
    if len(X) == 28:
        q = {g: p[g] * G[g] for g in G}
        # p and q each consist of two distinct irreducibles, all four disjoint.
        a, b = avg(G, lambda g: p[g] ** 2), avg(G, lambda g: p[g] * q[g])
        assert (a, b) == (2, 0)
        assert avg(G, lambda g: w[g] * p[g]) == avg(G, lambda g: w[g] * q[g]) == 2
        assert avg(G, w.get) == avg(G, lambda g: w[g] * G[g]) == 1
        r = {g: w[g] - p[g] - q[g] for g in G}
        assert avg(G, lambda g: r[g] ** 2) == 2 and avg(N, r.get) == 0
    else:
        assert h + (len(X) - n) // 6 == 8 < end
print("Minimum total dimension", 8 * (1 + 1 + 6))
