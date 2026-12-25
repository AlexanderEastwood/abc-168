"""Exact finite illustrations for the global-control minimality proof."""
from collections import Counter
from itertools import combinations, permutations, product
from functools import reduce
from operator import xor

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def vec(x, d):
    return x | (1 << d)  # append the global control coordinate


def outer(x, d):
    v = vec(x, d)
    return sum(v << ((d+1)*i) for i in range(d+1) if v >> i & 1)


def minima(slots, d):
    counts = Counter(slots)
    types = sorted(counts)
    mat = {t: outer(t, d) for t in types}
    images = [0]
    for t in types:
        images += [x ^ mat[t] for x in images]
    goal = reduce(xor, (mat[t] for t in slots), 0)
    possible = [frozenset(t for i, t in enumerate(types) if m >> i & 1)
                for m, g in enumerate(images) if g == goal]
    return {a for a in possible if len(a) == min(map(len, possible))}


def check_cube():
    cube = frozenset(range(8))
    affine = []
    for origin in cube:
        for b in permutations(range(1, 8), 3):
            f = tuple(reduce(xor, (e for i,e in enumerate(b) if x >> i & 1), origin)
                      for x in range(8))
            if len(set(f)) == 8:
                affine.append(f)
    assert len(affine) == 1344
    cases = 0
    for choice in combinations(cube, 4):
        a = frozenset(choice)
        b = cube - a
        assert any({x ^ j for x in a} == b for j in range(1, 8))
        slots = list(cube) + list(b)
        assert minima(slots, 3) == {a, b}
        assert minima(slots+[8], 4) == {a | {8}, b | {8}}
        autos = [f for f in affine if {f[t] for t in a} == a]
        for part in (a, b):
            assert len({tuple(f[t] for t in sorted(part)) for f in autos}) == 24
        cases += 1
    assert cases == 70
    print("Single relation: 70 ordered splits, with and without one extra point, verified.")
    # The first separated pair. The two color classes are parallel planes.
    slots = list(cube) + list(range(4, 8)) + [7, 7]
    a = frozenset(range(4))
    b = cube - a
    assert len(slots) == 14 and minima(slots, 3) == {a, b}
    counts = Counter(slots)
    autos = [f for f in affine if all(counts[t] == counts[f[t]] for t in cube)]
    assert len({tuple(f[t] for t in sorted(a)) for f in autos}) == 24
    assert len({tuple(f[t] for t in sorted(b)) for f in autos}) == 6
    assert all(f[7] == 7 for f in autos)
    print("Fourteen slots: 24 versus 6 permutations, longest cycles 4 versus 3.")


def check_planes():
    planes = [frozenset(range(y*4, y*4+4)) for y in (1, 2, 3)]
    slots = list(range(4, 16))
    assert minima(slots, 4) == set(planes)
    for extra in range(4):
        assert minima(slots+[extra], 4) == {p | {extra} for p in planes}
    assert minima(slots+[16], 5) == {p | {16} for p in planes}
    for t in slots:
        assert minima(slots+[t], 4) == {p - {t} for p in planes if t in p}
    for y in (1, 2, 3):
        perms = set()
        for l1,l2 in permutations((1,2,3),2):
            L = [0,l1,l2,l1 ^ l2]
            for b1,b2 in product(range(4), repeat=2):
                B = [0,b1,b2,b1 ^ b2]
                perms.add(tuple(L[w] ^ B[y] for w in range(4)))
        assert len(perms) == 24
    print("Two relations: 18 placements or multiplicities, all three plane actions verified.")


check_cube()
check_planes()
