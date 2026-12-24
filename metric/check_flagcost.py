"""Exact comparison of likelihood polynomials, labels and forests."""
from itertools import combinations_with_replacement, product
from collections import Counter
from fractions import Fraction as Q
from math import prod


def acyclic(edges):
    components = list(range(8))
    for i, j in edges:
        a, b = components[i], components[j]
        if a == b:
            return False
        components = [b if k == a else k for k in components]
    return True


def check(edges, decode=False):
    polynomials, vectors, counts = {}, {}, Counter()
    masses = {}
    # A vertex j represents the factor 1 + slope(j) z.
    slopes = (2, 3, 4, 5, -3, -4, -5, -6)
    for choices in product((0, 1), repeat=len(edges)):
        selected = [e[c] for c, e in zip(choices, edges)]
        cs = tuple(selected.count(i) for i in range(8))
        p = [1]
        for v in selected:
            p = [a + slopes[v]*b for a, b in zip(p+[0], [0]+p)]
        p = tuple(p)
        assert polynomials.setdefault(p, cs) == cs
        assert vectors.setdefault(cs, p) == p
        subset = [e for c, e in zip(choices, edges) if c]
        if acyclic(subset):
            counts[len(subset)] += 1
        if decode:
            mass = prod(Q(abs(slopes[e[1-c]]), slopes[e[0]]-slopes[e[1]])
                        for c, e in zip(choices, edges))
            masses[choices] = cs, mass
    assert sum(counts.values()) == len(vectors)
    if decode:
        for z in (Q(0), Q(1, 9), -Q(1, 10)):
            total, baseline, direct = Counter(), Counter(), {}
            for choices, (cs, mass) in masses.items():
                x = prod(1+slopes[e[c]]*z for c, e in zip(choices, edges))*mass
                direct[choices] = x
                total[cs] += x
                baseline[cs] += mass
            assert sum(total.values()) == 1
            for choices, (cs, mass) in masses.items():
                assert total[cs]*mass/baseline[cs] == direct[choices]
    return len(vectors), counts


def main():
    square = list(product((0, 1), (4, 5)))
    tested = 0
    for size in range(8):
        for edges in combinations_with_replacement(square, size):
            check(edges)
            tested += 1
    for mask in product((False, True), repeat=9):
        check([e for e, bit in zip(product(range(3), range(4, 7)), mask) if bit])
        tested += 1
    print("Graph instances including parallel slots:", tested)
    cases = [[(0, 4)]*4, square, [(i, i+4) for i in range(4)]]
    for edges, expected in zip(cases, [5, 15, 16]):
        size, counts = check(edges, True)
        assert size == expected
        doubled = check(edges*2, True)[0]
        assert doubled == sum(number*(2**k) for k, number in counts.items())
        print("Exact decoder and forest counts, original and doubled:", size, doubled)


if __name__ == '__main__':
    main()
