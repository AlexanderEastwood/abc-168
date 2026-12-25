"""Exact tests for energy-preserving companion controls, standard library only."""

from functools import lru_cache
from itertools import product


def partitions(n, lo=1):
    if not n:
        yield ()
    for k in range(lo, n + 1):
        for tail in partitions(n - k, k):
            yield (k,) + tail


def threshold(parts):
    # Units 1/(9*d). The row and column each need d units and mixed needs 7*d.
    d = sum(parts)
    sums = {0}
    for x in parts:
        sums |= {s + 9 * x for s in sums}
    return 50 if 7 * d in sums else 57 if 9 * max(parts) <= 8 * d else 64


@lru_cache(None)
def best(parts, r, c):
    """Minimum peak dimension by exhaustive integer transportation.

    A feasible real table with integral margins can be made integral without
    adding positive entries. A cycle of nonintegral entries allows alternating
    +/- changes until one turns integral. A forest with any fractional entry
    would have a leaf contradicting integrality of a margin.
    """
    total = 9 * sum(parts)
    if r + c > total:
        return 1000
    if not parts:
        return 0
    q = 9 * parts[0]
    rest = total - q
    result = 1000
    for x in range(max(0, r - rest), min(r, q) + 1):
        for y in range(max(0, c - rest, r + c - rest - x), min(c, q - x) + 1):
            z = q - x - y
            cost = 1 + 7 * (x > 0) + 7 * (y > 0) + 49 * (z > 0)
            if cost < result:
                result = min(result, max(cost, best(parts[1:], r - x, c - y)))
    return result


def projections():
    # Entries of 64 times the four orthogonal projections. Verify complete
    # matrix products at one row. Permutation invariance gives all rows.
    labels = list(product(range(8), repeat=2))

    def entry(s, i, j):
        a = 8 * (i[0] == j[0]) - 1 if s & 1 else 1
        b = 8 * (i[1] == j[1]) - 1 if s & 2 else 1
        return a * b

    for i in labels:
        assert [entry(s, i, i) for s in range(4)] == [1, 7, 7, 49]
        for j in labels:
            assert sum(entry(s, i, j) for s in range(4)) == 64 * (i == j)
    i = labels[0]
    for j, s, t in product(labels, range(4), range(4)):
        lhs = sum(entry(s, i, k) * entry(t, k, j) for k in labels)
        assert lhs == 64 * (s == t) * entry(s, i, j)
    print("Sector ranks and mutually orthogonal projections: 1, 7, 7, 49")


def main():
    projections()
    counts = {50: 0, 57: 0, 64: 0}
    for d in range(1, 19):
        for parts in partitions(d):
            v = best(parts, d, d)
            assert v == threshold(parts), (parts, v)
            counts[v] += 1
        best.cache_clear()
    print("All integer partitions of denominators 1 through 18:", sum(counts.values()))
    print("Peak multiplicity counts:", counts)
    for parts in [(2, 7), (1, 1), (1, 9)]:
        d = sum(parts)
        print("Blank weights", parts, "divided by", d, "require", best(parts, d, d))
    for length in range(1, 51):
        parts = (1,) * length
        assert threshold(parts) == (64 if length == 1 else 57 if length % 9 else 50)
    print("Equal weights, 1 through 50 occupied energies: threshold formula verified")


if __name__ == "__main__":
    main()


def penalty_check():
    # Two occupied energies, one unused. We allow arbitrary couplings of
    # the three tangent sectors to energies in units of 1/27.
    def splits(total):
        for a in range(total + 1):
            for b in range(total - a + 1):
                yield a, b, total - a - b

    count = 0
    for row, col, mix in product(splits(3), splits(3), splits(21)):
        q = [sum(values) for values in zip(row, col, mix)]
        h = max(
            (e != 2) + 7 * (row[e] > 0) + 7 * (col[e] > 0) + 49 * (mix[e] > 0)
            for e in range(3)
        )
        for w in range(1, 27):
            p = (w, 27 - w, 0)
            bound = max(
                21 * (h < 50),
                min(abs(s - 21) for s in (0, w, 27 - w, 27)) * (h < 57),
                max(0, max(p) - 24) * (h < 64),
            )
            assert sum(abs(a - b) for a, b in zip(p, q)) >= 2 * bound
            count += 1
    print("Total variation penalty, integer allocations tested:", count)


if __name__ == "__main__":
    penalty_check()


def unchanged_check():
    # Exact two-energy transport with total mass 64 units.
    costs = {}
    for fixed, row, col, mixed in product(range(2), range(8), range(8), range(50)):
        a = fixed + row + col + mixed
        if a in (0, 64):
            continue
        first = 1 + 7 * (row > 0) + 7 * (col > 0) + 49 * (mixed > 0)
        second = 1 + 7 * (row < 7) + 7 * (col < 7) + 49 * (mixed < 49)
        costs[a] = min(costs.get(a, 64), max(first, second))
    for a in range(1, 64):
        t = max(a, 64 - a)
        assert costs[a] == (50 if t in (49, 50) else 57 if t <= 57 else 64)
    assert costs[49] == 50 and threshold((49, 15)) == 57
    print(
        "Perfect data-preserving endpoint tested for all 63 two-energy splits of 64 units"
    )


if __name__ == "__main__":
    unchanged_check()


def optimal_cost_example():
    from math import acos, pi, sqrt

    possibilities = []
    for u, row, col in product(range(2), range(8), range(8)):
        mix = 49 - u - row - col
        x = 1 + 7 * (row > 0) + 7 * (col > 0) + 49 * (mix > 0)
        y = 1 + 7 * (row < 7) + 7 * (col < 7) + 49 * (mix < 49)
        if max(x, y) <= 50:
            possibilities.append((u, row, col, mix))
    assert possibilities == [(0, 0, 0, 49)]
    constrained = (49 * pi * pi / 4 + 15 * acos(1 / sqrt(15)) ** 2) / 64
    free = acos(1 / 8) ** 2
    assert 1.09654 < constrained / free < 1.09655
    print(
        "Perfect cost times duration: %.8f constrained, %.8f free" % (constrained, free)
    )


if __name__ == "__main__":
    optimal_cost_example()
