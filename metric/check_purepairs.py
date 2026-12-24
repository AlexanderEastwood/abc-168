"""Finite tests for fixed pure pairs with sender limits. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, log2
from random import Random


def tree_list(n, edges):
    answer = []
    for ids in combinations(range(len(edges)), n-1):
        seen = {0}
        for _ in range(n):
            for i in ids:
                if seen.intersection(edges[i]):
                    seen.update(edges[i])
        if len(seen) == n:
            deg = Counter(v for i in ids for v in edges[i])
            answer.append((ids, tuple(deg[i]-1 for i in range(n))))
    return answer


def prices(n, edges, trees, a, w):
    """Check the bottleneck lemma and reduce prices in a coordinate box."""
    def minimum(v):
        vals = [sum(w[j] for j in ids) + sum(x*y for x, y in zip(v, costs))
                for ids, costs in trees]
        z = min(vals)
        tight = [tr for tr, val in zip(trees, vals) if val == z]
        return z, tight

    initial, tight = minimum(a)
    v = list(a)
    for i in range(n):
        # Integer prices allow a zero derivative on the tight trees to
        # persist only fractionally. Move exactly to the next breakpoint.
        if not v[i] or any(costs[i] for ids, costs in tight):
            continue
        reduction = v[i]
        for ids, costs in trees:
            if costs[i]:
                gap = (sum(w[j] for j in ids)
                       + sum(x*y for x, y in zip(v, costs)) - initial)
                reduction = min(reduction, F(gap, costs[i]))
        v[i] -= reduction
        z, tight = minimum(v)
        assert z == initial
    assert all(not v[i] or any(d[i] for ids, d in tight) for i in range(n))
    lengths = [v[i]+v[j]+x for (i, j), x in zip(edges, w)]
    largest = {max(lengths[i] for i in ids) for ids, d in tight}
    assert len(largest) == 1
    return initial, largest.pop()


def bottleneck():
    n = 4
    complete = list(combinations(range(n), 2))
    cases = 0
    for flag in product((0, 1), repeat=len(complete)):
        edges = [e for e, yes in zip(complete, flag) if yes]
        trees = tree_list(n, edges)
        if not trees:
            continue
        for a in product(range(3), repeat=n):
            for w in product((0, 1), repeat=len(edges)):
                z, b = prices(n, edges, trees, a, w)
                assert b <= z
                cases += 1
    print("Four-site bottleneck tests:", cases)
    rng = Random(16838)
    n = 5
    edges = list(combinations(range(n), 2))
    trees = tree_list(n, edges)
    for _ in range(192):
        a = [rng.randrange(8) for _ in range(n)]
        w = [rng.randrange(8) for _ in edges]
        z, b = prices(n, edges, trees, a, w)
        assert b <= z
    print("Five-site seeded tests:", 192)
    edges = [(0, 1), (0, 2), (1, 2)]
    z, b = prices(3, edges, tree_list(3, edges), [1]*3, [0]*3)
    assert (z, b) == (1, 2)
    print("Three sites with unit sender prices: Z = 1, B = 2")


def triangle():
    # A star gives one effective bit per target bit. Silent permutations
    # give one effective bit per two. Compare against direct enumeration.
    cases = 0
    triples = list(product(range(4), repeat=3))
    for u in triples:
        for c in triples:
            for b in range(1, 6):
                h = min(b, (b+sum(c))//2, sum(u)//2, sum(u)-max(u),
                        min(x+y for x, y in zip(c, u)))
                good = 0
                for stars in product(*(range(x+1) for x in c)):
                    k = sum(stars)
                    if k > b:
                        continue
                    silent = min((b-k)//2, min(x+s-k for x, s in zip(u, stars)))
                    if silent >= 0:
                        good = max(good, k+silent)
                assert good == h
                cases += 1
    print("Three-site effective label allocations:", cases)


def middle_link():
    # Bipartition across the middle link gives exact overlap (9/10)^N.
    # A type with k appearances of the second symbol has multiplicity M.
    # Its probability times M / 2^N is the square of its contribution
    # to the uniform-label amplitude before resolving the type.
    for n in range(1, 97):
        terms = [comb(n, k)*2**(n-k) for k in range(n+1)]
        assert sum(terms)**2 == 9**n
        assert sum(comb(n, k)*4**(n-k) for k in range(n+1)) == 5**n
        mixed = sum(v*v for v in terms)
        assert max(terms)**2 <= mixed <= 9**n <= (n+1)*mixed
        assert 9**n <= (n+1)**2*max(terms)**2
        peak = terms.index(max(terms))
        assert abs(3*peak-n) <= 2
    print("Type versus coherent overlap: 96 exact tests")
    print("Middle pair (4/5, 1/5) at R = 1: exponent %.8f" % log2(10/9))
    print("N = 96 dominant type, first symbol: %d of 96" % (96-peak))


if __name__ == "__main__":
    bottleneck()
    triangle()
    middle_link()
