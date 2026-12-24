"""Exact finite checks for the unequal-price sender bound. No packages."""
from itertools import combinations, product
from math import prod
from fractions import Fraction
from random import Random


def trees(vertices, edges):
    for trial in combinations(edges, len(vertices)-1):
        seen = {vertices[0]}
        for _ in vertices:
            for e in trial:
                if seen.intersection(e):
                    seen.update(e)
        if len(seen) == len(vertices):
            yield trial


def example():
    v = 'ABCDEF'
    edges = 'AC AE BD BE CD CF DF'.split()
    ts = list(trees(v, edges))
    counts = [tuple(''.join(t).count(x)-1 for x in v) for t in ts]
    caps = (1, 1, 1, 1, 0, 0)
    prices = (0, 0, 1, 1, 2, 2)

    def dot(x, y):
        return sum(i*j for i, j in zip(x, y))

    two = [(1, 1, 1, 0, 1, 0), (1, 0, 1, 2, 0, 0)]
    assert all(a in counts for a in two)
    passed = 0
    for group in product((0, 1), repeat=6):
        assert min(dot(group, a) for a in two) <= dot(group, caps)
        passed += 1
    assert min(dot(prices, a) for a in counts) == 3
    assert dot(prices, caps) == 2
    blocks = ['A', 'B', 'AC', 'BD', 'ABCDE', 'F']
    assert all(sum(bool(set(e).intersection(b)) for b in blocks) == 3
               for e in edges)
    print('Six stations, trees:', len(ts), 'group tests passed:', passed)
    print('Weighted budget 2, minimum 3, pair penalty 0.')


    base = 'AC BD BE CD CF'.split()
    changes = [('CD', e) for e in ('AB','AD','BC')] + [('CF','AF'), ('CF','BF')]
    plans = [base, base] + [[b if e == a else e for e in base] for a,b in changes]
    assert all(list(trees(v, t)) == [tuple(t)] for t in plans)
    assert sum(dot(prices, [''.join(t).count(x)-1 for x in v]) for t in plans) == 15
    print('Complete graph weighted minimum 15, allowance 14.')


def partitions(vertices):
    if not vertices:
        yield ()
        return
    x = vertices[-1]
    for pi in partitions(vertices[:-1]):
        yield pi + (x,)
        for j in range(len(pi)):
            yield pi[:j] + (pi[j]+x,) + pi[j+1:]


def nested(first, second):
    return all(any(set(a) <= set(b) for b in second) for a in first)


def prices():
    """Compare every connected simple 4-vertex graph with the nested tests."""
    v = 'ABCD'
    edges = [''.join(e) for e in combinations(v, 2)]
    graphs = []
    for flags in product((0, 1), repeat=len(edges)):
        avail = [e for e, yes in zip(edges, flags) if yes]
        ts = list(trees(v, avail))
        if ts:
            graphs.append((flags, ts))
    tests = equal = layers = 0
    for values in product(range(3), repeat=len(v)):
        d = dict(zip(v, values))
        feasible = []
        for a in partitions(''.join(x for x in v if d[x] == 0)):
            for m in partitions(''.join(x for x in v if d[x] < 2)):
                if not nested(a, m):
                    continue
                for b in partitions(v):
                    if not nested(m, b):
                        continue
                    parts = a+m+b
                    weights = []
                    for e in edges:
                        def crossed(z):
                            return all(any(i in s for s in z) for i in e) and not any(
                                set(e) <= set(s) for s in z)
                        h = sum(bool(set(e).intersection(block)) for block in parts)
                        cost = sum(int(crossed(z)) for j, z in enumerate((a, m, b))
                                   if sum(d[i] for i in e) <= j)
                        assert max(0, h-3) == cost
                        weights.append(cost)
                    feasible.append((len(parts)-3, weights))
                    layers += 1
        for flags, ts in graphs:
            optimum = min(sum(d[x] for x in ''.join(t))-sum(values) for t in ts)
            lower = max(q-sum(z*w for z, w in zip(flags, wt)) for q, wt in feasible)
            assert lower <= optimum
            if any(all(sum(d[i] for i in e) <= 3 for e in t) for t in ts):
                assert lower == optimum
                equal += 1
            tests += 1
    print('Nested systems:', layers, 'graph-price instances:', tests)
    print('Instances with a tree avoiding price-four edges:', equal)


def contractions():
    """Exact comparison on the six-site example with nondiagonal effects."""
    rng = Random(3706)
    vertices = 'ABCDEF'
    edges = 'AC AE BD BE CD CF DF'.split()
    local = [[i for i, e in enumerate(edges) if v in e] for v in vertices]
    terms = [(prod(x+3 for x in xs),
              [sum(xs[i] << j for j, i in enumerate(row)) for row in local])
             for xs in product((0, 1), repeat=len(edges))]
    for _ in range(8):
        vectors = [[rng.randint(-2, 2) for _ in range(2**len(row))] for row in local]
        norms = [sum(x*x for x in vec) for vec in vectors]
        assert min(norms) > 0

        def marginal(block):
            # Project each tested site onto its normalized vector. Sum
            # amplitudes for each remaining configuration before squaring.
            group = [vertices.index(x) for x in block]
            sums = {}
            for scale, ix in terms:
                key = tuple(x for i, x in enumerate(ix) if i not in group)
                weight = scale*prod(vectors[i][ix[i]] for i in group)
                sums[key] = sums.get(key, 0)+weight
            norm = 5**(2*len(edges))*prod(norms[i] for i in group)
            return Fraction(sum(x*x for x in sums.values()), norm)

        p = marginal(vertices)
        q = prod(marginal(block) for block in ('A', 'B', 'AC', 'BD', 'ABCDE', 'F'))
        assert 0 < p**3 <= q <= 1
    print('Exact frozen comparisons on seven entangled pairs: 8')


if __name__ == '__main__':
    example()
    prices()
    contractions()
