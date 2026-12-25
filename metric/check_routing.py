"""Exact finite tests for the minimal independent ABC summary and its tick symmetries."""
from itertools import permutations, product

# Infinity has label 7. Compose permutations from right to left.
X = tuple(range(8))
A = tuple((i+2) % 7 for i in range(7)) + (7,)
D = tuple(-i % 7 for i in range(7)) + (7,)
S = (7,) + tuple(pow(i, -1, 7) for i in range(1, 7)) + (0,)


def mul(f, g):
    return tuple(f[x] for x in g)


def inv(f):
    return tuple(f.index(i) for i in X)


def conjugate(f, g):
    return mul(f, mul(g, inv(f)))


def commute(f, g):
    return mul(f, g) == mul(g, f)


def closure(generators):
    waiting, seen = [X], {X}
    while waiting:
        g = waiting.pop()
        for a in generators:
            h = mul(a, g)
            if h not in seen:
                waiting.append(h)
                seen.add(h)
    return seen


B, C = mul(A, S), mul(A, mul(S, D))
G = closure((A, B, C))
assert G == closure((A, S, D))
assert len(G) == len({g[:3] for g in G}) == 336
fixed = {g: sum(i == v for i, v in enumerate(g)) for g in G}
M = {g for g in G if g != X and fixed[g] == 2}
assert max(fixed[g] for g in G if g != X) == 2
assert len(M) == 140 and closure(M) == G
h, k = [tuple((2*i+b) % 7 for i in range(7)) + (7,) for b in (0, 1)]
assert {h, k, S, D} <= M and not commute(h, k)
assert all(not (commute(h, f) and commute(k, f)) for f in M)
assert all(fixed[f]*fixed[g] < 16 for f in G-{X} for g in G-{X})
print("336 single-slot controls, 140 maximizing elements in one generating component.")

raw = {(A[i], B[i], C[i]) for i in X}
normalizers, ticks = set(), set()
for f in permutations(X):
    if all(conjugate(f, g) in G for g in (A, B, C)):
        normalizers.add(f)
        if {(f[a], f[b], f[c]) for a, b, c in raw} == raw:
            ticks.add(f)
assert normalizers == G
assert ticks == {conjugate(A, v) for v in (X, S, D, mul(S, D))}
assert {f for f in ticks if commute(f, A)} == {X}
print("All 40320 local permutations tested. 336 normalizers, 4 preserving the raw tensor, 1 also fixing A.")


def array(n):
    return {tuple(tuple(p[x] for x in q) for p in (A, B, C)) for q in product(X, repeat=n)}


def apply(f, q):
    return tuple(g[x] for g, x in zip(f, q))


pairs = array(2)
actions = set()
for f in product(ticks, repeat=2):
    for step in (-1, 1):
        def update(q):
            return apply(f, q[::step])
        assert {tuple(update(q) for q in term) for term in pairs} == pairs
        actions.add(tuple(update(q) for q in product(X, repeat=2)))
assert len(actions) == 32
print("All 32 predicted two-slot actions are distinct and preserve all 64 terms.")


def rotate(q, j):
    return q[-j:] + q[:-j]


ring = array(4)
for step in range(4):
    assert {tuple(rotate(q, step) for q in term) for term in ring} == ring
assert len(ring) == 8**4
for step in (0, 1):
    q, visits = (1, 0, 0, 0), []
    for tick in range(5):
        visits.append(q.index(1))
        q = rotate(q, step)
    assert visits == [(step*j) % 4 for j in range(5)]
    print("Four slots, 4096 terms, unit triangle cost 18. Signal sites", visits)

# Dropping normalization of addressed controls while keeping all simultaneous ones.
def switch(q):
    a, b, c = q
    return (a, c, b) if a in (b, c) else q


triples = tuple(product(X, repeat=3))
assert all(switch(switch(q)) == q for q in triples)
for g in G:
    assert all(switch(apply((g,)*3, q)) == apply((g,)*3, switch(q))
               for q in triples)
assert {tuple(switch(q) for q in term) for term in array(3)} == array(3)
u, v = (0, 0, 1), (2, 0, 1)
difference = lambda a,b: sum(x != y for x,y in zip(a,b))
assert difference(u,v) == 1 and difference(switch(u),switch(v)) == 3
print("All 336 simultaneous controls preserved. A three-slot involution spreads one difference to three.")
