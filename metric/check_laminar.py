"""Exact price checks and rational tests with non-diagonal binary effects."""
from fractions import Fraction
from itertools import combinations, product
from math import prod
from random import Random


def components(n, edges):
    sets = [{i} for i in range(n)]
    for i, j in edges:
        a, b = next(s for s in sets if i in s), next(s for s in sets if j in s)
        if a is not b:
            a.update(b)
            sets.remove(b)
    return sets


def durations(n, edges, prices):
    length = lambda e: sum(prices[i] for i in e)
    last = max(map(length, edges)) + 1
    blocks = {}
    for step in range(last):
        for group in components(n, [e for e in edges if length(e) <= step]):
            if all(prices[i] <= step for i in group):
                key = tuple(sorted(group))
                blocks[key] = blocks.get(key, 0)+1
    for i in range(n):
        assert sum(d for g, d in blocks.items() if i in g) == last-prices[i]
    return last, blocks


def prices_test():
    n = 4
    pairs = list(combinations(range(n), 2))
    count = 0
    for flags in product((False, True), repeat=len(pairs)):
        edges = [e for e, keep in zip(pairs, flags) if keep]
        trees = [t for t in combinations(edges, n-1) if len(components(n, t)) == 1]
        if not trees:
            continue
        degree = [tuple(sum(i in e for e in t)-1 for i in range(n)) for t in trees]
        for a in product(range(4), repeat=n):
            price = min(sum(x*y for x, y in zip(a, d)) for d in degree)
            last, blocks = durations(n, edges, a)
            assert sum(blocks.values())-last == price
            count += 1
    print("Four-site graph and sender-price checks:", count)


def effect_test():
    # Complete graph, product of local rank-one projectors with signed amplitudes.
    n = 4
    edges = list(combinations(range(n), 2))
    rng = Random(370168)
    count = 0
    assignments = list(product((0, 1), repeat=len(edges)))
    for _ in range(6):
        amps = [rng.choice(((3, 4), (4, 3))) for _ in edges]
        vectors = [[rng.randint(-3, 3) for _ in range(8)] for _ in range(n)]
        norms = [sum(x*x for x in vec) for vec in vectors]
        code = [[sum(v << k for k, v in enumerate(bit for bit, e in zip(bits, edges)
                                                    if i in e)) for i in range(n)]
                for bits in assignments]
        values = {}
        for size in range(1, n+1):
            for block in combinations(range(n), size):
                # Resolve the boundary in its Schmidt basis, summing coherently
                # within each boundary word and incoherently over distinct words.
                inside = [k for k, (i, j) in enumerate(edges) if i in block and j in block]
                boundary = [k for k, (i, j) in enumerate(edges) if (i in block) != (j in block)]
                rows = {}
                for bits, ix in zip(assignments, code):
                    if any(x and k not in inside and k not in boundary
                           for k, x in enumerate(bits)):
                        continue
                    key = tuple(bits[k] for k in boundary)
                    coeff = prod(amps[k][bits[k]] for k in inside+boundary)
                    rows[key] = rows.get(key, 0) + coeff * prod(vectors[i][ix[i]] for i in block)
                den = prod(norms[i] for i in block) * 25**(len(inside)+len(boundary))
                values[block] = Fraction(sum(y*y for y in rows.values()), den)
        p = values[tuple(range(n))]
        assert 0 < p <= 1
        for a in product((1, 2, 4), repeat=n):
            last, blocks = durations(n, edges, a)
            assert p**last <= prod(values[g]**d for g, d in blocks.items())
            count += 1
    print("Exact non-diagonal effect comparisons:", count)


if __name__ == '__main__':
    prices_test()
    effect_test()
