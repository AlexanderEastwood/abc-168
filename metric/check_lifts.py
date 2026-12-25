"""Exact checks for the route lift theorem. Standard library only."""
from itertools import permutations, product
from functools import reduce
from operator import xor
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

# Root rotation A, cleared by 17 and then reduced modulo 17.
def mul(x, y):
    return tuple(tuple(sum(a*b for a, b in zip(r, c)) % 17
                       for c in zip(*y)) for r in x)


def scaled(s):
    return ((17*5*pow(13,-1,17) % 17, -s*17*12*pow(13,-1,17) % 17, 0, 0, 0),
            (s*17*12*pow(13,-1,17) % 17, 17*5*pow(13,-1,17) % 17, 0, 0, 0),
            (0, 0, 15, -s*8 % 17, 0),
            (0, 0, s*8 % 17, 15, 0),
            (0, 0, 0, 0, 0))


V = tuple(tuple(int(i == j) for j in range(5)) for i in (4,3,2,1,0))
for s in (-1, 1):
    x = scaled(s)
    assert mul(x, x) == tuple(tuple(30*a % 17 for a in r) for r in x)
    assert x[2][2] == 15
    for h in (-1, 1):
        y = scaled(h)
        assert mul(mul(x, V), y) == tuple(tuple(x[i][2]*y[2][j] % 17
                                                for j in range(5)) for i in range(5))
print("Root rotation mod 17. Both signs and all four intervening products verified.")


# Enumerate the complete incidence code. Types are distinct strings of digits.
def automorphisms(types, marks):
    places = range(len(types))
    rows = [sum((letter in t) << i for i,t in enumerate(types)) for letter in '123456']
    code = {reduce(xor, (row for row,b in zip(rows,mask) if b), 0)
            for mask in product((0,1), repeat=len(rows))}
    assert len(code) == (64 if len(types) >= 11 else 16 if len(types) == 8 else 8)
    dual = [w for w in range(1 << len(types))
            if all(bin(w & row).count("1") % 2 == 0 for row in rows)]
    assert len(dual) * len(code) == 1 << len(types)
    blocks = {}
    for i in places:
        invariant = tuple(sorted(bin(w).count("1") for w in dual if w >> i & 1))
        blocks.setdefault((invariant, marks(types[i])), []).append(i)
    order = sum(blocks.values(), [])
    result = []
    for pieces in product(*(permutations(b) for b in blocks.values())):
        pi = dict(zip(order, sum(pieces, ())))
        if all(sum(1 << pi[i] for i in places if row >> i & 1) in code for row in rows):
            result.append({types[i]: types[pi[i]] for i in places})
    return result


def statistics(group, names):
    tuples = set(tuple(f[n] for n in names) for f in group)
    orbits = {frozenset(f[n] for f in group) for n in names}
    longest = 0
    for f in group:
        for n in names:
            m, k = f[n], 1
            while m != n:
                m, k = f[m], k+1
            longest = max(longest, k)
    return len(tuples), sorted(map(len,orbits),reverse=True), longest


even = "4 124 134 234".split()
odd = "14 24 34 1234".split()
common = "45 46 2345 346 1345 2346 12456".split()
all_types = even + odd + common
slots = even + odd*2 + common
counts = Counter(slots)
assert len(slots) == 19 and len(counts) == 15


def swap(pairs):
    f = {t:t for t in all_types}
    for a,b in pairs:
        f[a], f[b] = b,a
    return f


u = swap([('124','134'),('14','1234'),('45','2345')])
v = swap([('4','234'),('124','134'),('46','2346')])
uv = {t:u[v[t]] for t in all_types}
assert uv == {t:v[u[t]] for t in all_types}
expected = [swap([]), u, v, uv]
for i, half in enumerate((even, odd)):
    names = half + common
    raw = automorphisms(names, lambda _: None)
    full = automorphisms(all_types, lambda t:(t in names,counts[t]))
    assert len(full) == 4 and all(f in full for f in expected)
    # Even dropping the multiplicity condition, the code alone eliminates long cycles.
    weaker = automorphisms(all_types, lambda t:t in names)
    assert len(weaker) == 4 and all(f in weaker for f in expected)
    for f in full:
        # Send first slot within a type to first, and second to second.
        slotmap = [next(j for j,x in enumerate(slots)
                        if x == f[t] and slots[:j].count(x) == slots[:pos].count(t))
                   for pos,t in enumerate(slots)]
        assert sorted(slotmap) == list(range(19))
        assert {slotmap[slots.index(t)] for t in names} == {slots.index(t) for t in names}
        controls = [sum(1 << j for j,x in enumerate(slots) if letter in x)
                    for letter in '123456']
        words = {reduce(xor,(c for b,c in zip(mask, controls) if b),0)
                 for mask in product((0,1),repeat=6)}
        assert all(sum(1 << slotmap[j] for j in range(19) if w >> j & 1) in words
                   for w in words)
    before, after = statistics(raw,names), statistics(full,names)
    assert before == [(48,[6,4,1],6), (32,[4,4,2,1],4)][i]
    assert after == [(4,[2,2,2,2,1,1,1],2), (4,[2,2,2,1,1,1,1,1],2)][i]
    print("First four types", ' '.join(half))
    print("Permutations, orbit sizes, longest cycle", before, "->", after)
print("All four routings lift by permutations of 19 slots in both constructions.")
cube = even + odd
slots = even + odd[:3]*2 + odd[3:]*4
counts = Counter(slots)
assert len(slots) == 14

def gram(types):
    return tuple(sum(a in t and b in t for t in types) % 2
                 for a in '1234' for b in '1234')


goal = gram(slots)
feasible = [subset for flags in product((0,1), repeat=8)
            for subset in [[t for t,b in zip(cube,flags) if b]]
            if gram(subset) == goal]
assert len(feasible) == 2 and even in feasible and odd in feasible
for i, names in enumerate((even, odd)):
    raw = automorphisms(names, lambda _:None)
    physical = automorphisms(cube, lambda t:(t in names, counts[t]))
    before, after = statistics(raw,names), statistics(physical,names)
    assert before == (24,[4],4)
    assert after == [(24,[4],4),(6,[3,1],3)][i]
    print("14 slots. Selection", ' '.join(names), before, "->", after)
