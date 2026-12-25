"""Exact finite checks for the one- and two-address control-covariant design."""
from collections import Counter
from itertools import combinations, product

points = range(8)  # Infinity has index 7.


def projective(a,b,c,d):
    for x in points:
        u,v = (a,c) if x == 7 else (a*x+b,c*x+d)
        yield u*pow(v,-1,7) % 7 if v%7 else 7


G,L = set(), set()
for a,b,c,d in product(range(7), repeat=4):
    w = (a*d-b*c) % 7
    if not w:
        continue
    g = tuple(projective(a,b,c,d))
    G.add(g)
    if w in (1,2,4):
        L.add(g)
assert len(G) == 336 and len(L) == 168
print("Group orders", len(G), len(L))


def orbit(row, group):
    return {tuple(row[i] for i in g) for g in group}


def opposite(row):
    return tuple(-x for x in row)


small = None
for group, expected in [(G,{28,42}), (L,{14,42})]:
    sizes = {k:set() for k in range(9)}
    for row in product((-1,1),repeat=8):
        k = row.count(1)
        images = orbit(row,group)
        sizes[k].add(len(images))
        if group is G and k == 4:
            assert opposite(row) in images
            if len(images) == 28:
                small = images
    assert list(sizes.values()) == [{1},{8},{28},{56},expected,{56},{28},{8},{1}]
    print("Four-subset orbit sizes", sorted(sizes[4]))


def partitions(prefix=(0,)):
    if len(prefix) == 8:
        yield prefix
    else:
        for name in range(max(prefix)+2):
            yield from partitions(prefix+(name,))


# All equality patterns of eight rows, with colors distinguished.
counts = Counter()
for x in partitions():
    k = len(set(x))
    size = len(orbit(x,G))
    counts[k] += 1
    if k >= 3:
        assert size >= 56
    if k == 2:
        assert size >= 8
assert sum(counts.values()) == 4140
print("Row equality patterns", sum(counts.values()))


def edge(i,j):
    return tuple(sorted((i,j)))


def matchings(X):
    if not X:
        yield ()
        return
    for j in X[1:]:
        for rest in matchings([k for k in X[1:] if k != j]):
            yield ((X[0],j),)+rest


matching_sizes = []
for M in matchings(list(points)):
    images = {frozenset(edge(g[i],g[j]) for i,j in M) for g in G}
    matching_sizes.append(len(images))
assert len(matching_sizes) == 105 and min(matching_sizes)>7
print("Matching orbit sizes",sorted(set(matching_sizes)))

J = (1,)*8


def tables(A,B):
    return {tuple(u*v for u,v in product(x,y)) for x,y in product(A,B)}


# Weights 1/252, 1/252 and 1/504 per table in the three orbits.
rows,cols,both = tables(small,[J]), tables([J],small), tables(small,small)
assert list(map(len,(rows,cols,both))) == [28,28,392]
assert len(rows|cols|both) == 448
masses = {t:1 + int(t not in both) for t in rows|cols|both}
assert sum(masses.values()) == 504 and all(sum(t) == 0 for t in masses)
assert all(sum(w*t[i] for t,w in masses.items()) == 0 for i in range(64))
assert all(sum(w*t[i]*t[j] for t,w in masses.items()) == -8
           for i,j in combinations(range(64),2))
print("448 tables verified, 64 mean signs zero and 2016 pair moments -1/63")

# Compare the two eight-answer examples in the interactive guide.
def generated(generators):
    start = tuple(points)
    found = {start}
    queue = [start]
    for u in queue:
        for v in generators:
            w = tuple(v[i] for i in u)
            if w not in found:
                queue.append(w)
                found.add(w)
    return found


moves = [tuple(projective(*mat)) for mat in [(1,2,0,1),(2,1,1,0),(2,-1,1,0)]]
assert generated(moves) == G
assert generated([tuple(projective(*mat)) for mat in [(1,1,0,1),(1,0,1,1)]]) == L
W = {tuple((-1)**(bin(a&i).count('1')+b) for i in points)
     for a in range(1,8) for b in [0,1]}
assert len(W) == 14
assert tuple(1 if 232 & (1<<i) else -1 for i in points) in small
for rows, target in [(W,[2,0,2]), (small,[28,28,28])]:
    counts = [sum(tuple(x[i] for i in move) in rows for x in rows) for move in moves]
    assert counts == target
    print(len(rows),"patterns. A, B, C retained counts", *counts)
