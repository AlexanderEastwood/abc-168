"""Exact finite checks of summary symmetries and four joint control schedules."""
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run without optimization.")

# Projective line. Label 7 is infinity. Composition reads right to left.
X = tuple(range(8))
A = tuple((i+2) % 7 for i in range(7)) + (7,)
D = tuple(-i % 7 for i in range(7)) + (7,)
S = (7,) + tuple(pow(i, -1, 7) for i in range(1, 7)) + (0,)


def compose(f, g):
    return tuple(f[x] for x in g)


def inverse(f):
    return tuple(f.index(i) for i in X)


def conjugate(f, g):
    return compose(f, compose(g, inverse(f)))


def closure(generators):
    seen, todo = {X}, [X]
    while todo:
        g = todo.pop()
        for a in generators:
            h = compose(a, g)
            if h not in seen:
                todo.append(h)
                seen.add(h)
    return seen


G = closure([A, S, D])
basis = [A, conjugate(S, A)]
L = closure(basis)
assert len(G) == 336 and len(L) == 168 and not {S, D} & L
assert compose(S, D) in L
assert closure([compose(conjugate(g, h), inverse(h)) for g in L for h in basis]) == L

vertices = {g for g in L if sum(x == g[x] for x in X) == 2}
u, v = [tuple((2*i+b) % 7 for i in range(7)) + (7,) for b in (0, 1)]
assert {u, v} <= vertices and compose(u, v) != compose(v, u)
assert all(any(compose(f, g) != compose(g, f) for g in (u, v)) for f in vertices)
assert closure(vertices) == L
print("Special projective group of order 168. Connected generating set of", len(vertices), "two-fixed-point elements.")

B, C = compose(A, S), compose(A, compose(S, D))
raw = set(zip(A, B, C))
normalizers, ticks, centralizers = set(), set(), set()
for f in permutations(X):
    if all(conjugate(f, g) in L for g in basis):
        normalizers.add(f)
        if {(f[a], f[b], f[c]) for a, b, c in raw} == raw:
            ticks.add(f)
        if all(conjugate(f, g) == g for g in basis):
            centralizers.add(f)
assert normalizers == G and centralizers == {X}
assert ticks == {conjugate(A, g) for g in (X, S, D, compose(S, D))}
assert {g for g in ticks if conjugate(g, A) == A} == {X}
print("40320 local permutations. 336 normalizers, 4 also preserving the array, 1 centralizer.")


def schedule(types):
    cols = [set(t) for t in types.split()]
    controls = '12345'
    p = range(len(cols))
    incidence = [[int(j in t) for t in cols] for j in controls]
    counts = tuple(tuple(sum(a*b for a, b in zip(r, s)) for s in incidence)
                   for r in incidence)
    # No nonempty subset sums to zero in the binary outer-product space.
    for mask in product((0, 1), repeat=len(cols)):
        if any(mask):
            assert any(sum(mask[i]*r[i]*s[i] for i in p) % 2
                       for r in incidence for s in incidence)
    code = {tuple(sum(b*r[i] for b, r in zip(mask, incidence)) % 2 for i in p)
            for mask in product((0, 1), repeat=len(controls))}
    dual = {tuple(i+1 for i in p if w[i]) for w in product((0, 1), repeat=len(cols))
            if all(sum(r[i]*w[i] for i in p) % 2 == 0 for r in incidence)}
    assert len(code)*len(dual) == 2**len(cols)
    autos = [f for f in permutations(p)
             if all(tuple(r[f[i]] for i in p) in code for r in incidence)]
    orbits = {frozenset(f[i] for f in autos) for i in p}

    def longest(f):
        best = 0
        for i in p:
            j, length = f[i], 1
            while j != i:
                j, length = f[j], length+1
            best = max(best, length)
        return best

    result = len(code), len(autos), sorted(map(len, orbits)), max(map(longest, autos))
    print(types, "code size, permutations, orbit sizes, longest cycle", result)
    return counts, dual - {()}, result


left = "4 124 134 234 5 45"
right = "14 24 34 1234 5 45"
for extra in ("", " 1"):
    c1, d1, r1 = schedule(left+extra)
    c2, d2, r2 = schedule(right+extra)
    assert c1 == c2
    assert d1 == {(1,2,3,4), (1,5,6), (2,3,4,5,6)}
    assert d2 == ({(1,2,3,4), (1,5,6,7), (2,3,4,5,6,7)} if extra else {(1,2,3,4)})
    assert r1 == ((32, 12, [1,1,2,3], 3) if extra else (16, 12, [1,2,3], 3))
    assert r2 == ((32, 72, [1,6], 6) if extra else (32, 48, [2,4], 4))

# A fixed device whose only two feasible selections give different tick groups.
cube_even = left.split()[:4]
cube_odd = right.split()[:4]
extra_types = ['5', '45', '1']
physical = cube_even + cube_odd*2 + extra_types
available = cube_even + cube_odd + extra_types
assert len(physical) == 15 and len(set(available)) == 11


def binary_overlap(types):
    return tuple(sum(i in t and j in t for t in types) % 2
                 for i in '12345' for j in '12345')


target = binary_overlap(physical)
feasible = set()
for mask in product((0, 1), repeat=len(available)):
    selected = frozenset(t for t, b in zip(available, mask) if b)
    if binary_overlap(selected) == target:
        feasible.add(selected)
assert feasible == {frozenset(cube_even + extra_types), frozenset(cube_odd + extra_types)}
print("One device, 15 slots, 2048 subsets. Exactly the two seven-address optima.")

# A global control exists in both minimum realizations on nineteen slots.
shared = ['45', '46', '2345', '346', '1345', '2346', '12456']
inventory = cube_even + cube_odd + shared
device = cube_even + cube_odd*2 + shared
assert len(device) == 19 and all('4' in t for t in device)


def moments(tags):
    return tuple(sum(i in t and j in t for t in tags) % 2
                 for i in '123456' for j in '123456')


# Every distinct type set with the desired binary overlap matrix.
def xor_terms(tags):
    result = 0
    for t in tags:
        result ^= columns[t]
    return result


columns = {t: sum(b << j for j, b in enumerate(moments([t]))) for t in inventory}
goal = xor_terms(device)
selections = [cube_even+shared, cube_odd+shared]
matches = set()
for pattern in product((0,1), repeat=len(inventory)):
    tags = tuple(t for t, keep in zip(inventory, pattern) if keep)
    if xor_terms(tags) == goal:
        matches.add(tags)
assert matches == set(map(tuple, selections))
print("19 slots, 32768 subsets, one global control, two 11-address optima.")


def global_example(tags):
    places = range(len(tags))
    dual = {frozenset(i for i in places if flags[i])
            for flags in product((0,1), repeat=len(tags))
            if all(sum(int(name in t)*f for f,t in zip(flags,tags)) % 2 == 0
                   for name in '123456')}
    assert len(dual) == 32 and all(len(d) % 2 == 0 for d in dual)
    # Every automorphism preserves the multiset of incident support sizes.
    classes = {}
    for i in places:
        fingerprint = tuple(sorted(len(d) for d in dual if i in d))
        classes.setdefault(fingerprint, []).append(i)
    order = sum(classes.values(), [])
    autos = []
    for blocks in product(*(permutations(block) for block in classes.values())):
        pi = dict(zip(order, sum(blocks, ())))
        if all(frozenset(pi[i] for i in d) in dual for d in dual):
            autos.append(pi)
    orbits = {frozenset(pi[i] for pi in autos) for i in places}
    longest = 0
    for pi in autos:
        for start in places:
            j, length = pi[start], 1
            while j != start:
                j, length = pi[j], length+1
            longest = max(longest, length)
    return len(autos), sorted(map(len, orbits)), longest


answers = list(map(global_example, selections))
assert answers == [(48, [1,4,6], 6), (32, [1,2,4,4], 4)]
print("Both codes have 64 words. Permutations, orbit sizes, longest cycle", answers)
