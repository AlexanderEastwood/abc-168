"""Finite checks for the timed, sender-limited coherent label protocol."""

from itertools import combinations, product
from math import inf
from random import Random


def paths(n, edges, delays, silent=()):
    # Positive delays on a tree, with outgoing directions disabled at silent sites.
    nbr = [[] for _ in range(n)]
    for (i, j), (a, b) in zip(edges, delays):
        nbr[i].append((j, a))
        nbr[j].append((i, b))
    dist = [[inf]*n for _ in range(n)]
    for root in range(n):
        stack = [(root, 0)]
        while stack:
            v, d = stack.pop()
            dist[root][v] = d
            if v not in silent:
                stack.extend((w, d+e) for w, e in nbr[v] if dist[root][w] == inf and e < inf)
    return dist, nbr


def pasts(edges, dist, time):
    return [sum(1 << i for i, (u, v) in enumerate(edges)
                if min(dist[u][j], dist[v][j]) <= time)
            for j in range(len(dist))]


def cover(past, m):
    for k in range(1, m+1):
        for choice in combinations(range(m), k):
            mask = sum(1 << e for e in choice)
            if all(mask & v for v in past):
                return choice
    raise AssertionError


def line(delays, caps, time, b):
    n = len(caps)
    edges = [(i, i+1) for i in range(n-1)]
    dist, _ = paths(n, edges, delays)
    past = pasts(edges, dist, time)
    d = [0]
    for j in range(1, n):
        best = d[-1]
        if j >= 2:
            best = max(best, d[-2] + b - caps[j-1])
        for i in range(j):
            if past[i] & past[j] == 0:
                best = max(best, d[i] + b)
        d.append(best)

    # Independent upper test: silence every subset and exhaustively cover
    # the resulting pasts, without using any interval recurrence.
    best = 0
    for mask in range(1 << (n-2)):
        silent = [i for i in range(1, n-1) if mask >> (i-1) & 1]
        new_dist, _ = paths(n, edges, delays, silent)
        k = len(cover(pasts(edges, new_dist, time), n-1))
        best = max(best, (k-1)*b - sum(caps[i] for i in silent))
    assert best == d[-1]

    # Cyclic decomposition into binary blocks, checking source reach,
    # exact number of independent equalities and sender budgets.
    counts = [0]*n
    exponent = 0
    for digit in range(b):
        cuts = [0] + [i+1 for i in range(n-1)
                      if digit in {z % b for z in range(d[i], d[i+1])}] + [n]
        sources = set()
        for a, z in zip(cuts, cuts[1:]):
            if a+1 == z:
                source = max(a-1, 0)
            else:
                source = next(e for e in range(a, z-1)
                              if all(past[i] >> e & 1 for i in range(a, z)))
            sources.add(source)
            for i in range(a+1, z-1):
                counts[i] += 1
        exponent += len(sources)-1
    assert exponent == best
    assert all(x <= y for x, y in zip(counts, caps))
    return best


def difference_test(n):
    # Vary all edge assignments and all subsets chosen as common sources.
    # Keep entire difference strings to check that the two absolute
    # labels remain equally weighted on each accepted record.
    accepted = 0
    for mask in range(1, 1 << (n-1)):
        records = {}
        chosen = [i for i in range(n-1) if mask >> i & 1]
        for x in product(range(2), repeat=n-1):
            diff = (0,)+tuple(a ^ b for a, b in zip(x, x[1:]))
            # Reconstruction using edge zero as a local origin.
            y = [0]
            for r in diff[1:]:
                y.append(y[-1] ^ r)
            assert all(y[j] ^ y[i] == x[j] ^ x[i] for i, j in combinations(chosen, 2))
            if len({y[i] for i in chosen}) == 1:
                records.setdefault(diff, []).append(x[chosen[0]])
        assert all(sorted(v) == [0, 1] for v in records.values())
        assert 2 * len(records) == 1 << (n-len(chosen))
        accepted += 1
    return accepted


def check_tree(n, edges, delays, time, silent):
    dist, nbr = paths(n, edges, delays, silent)
    past = pasts(edges, dist, time)
    chosen = cover(past, n-1)
    costs = [[min(dist[u][w], dist[v][w]) for u, v in edges] for w in range(n)]
    assignment = [min(chosen, key=lambda e: row[e]) for row in costs]
    assert set(chosen) == set(assignment)
    sends = [0]*n
    for w, e in enumerate(assignment):
        length = costs[w][e]
        assert length <= time
        if w in edges[e]:
            continue
        # Find the predecessor along an assigned source path.
        u = next(v for v, _ in nbr[w] if costs[v][e] + dist[v][w] == length)
        assert assignment[u] == e and u not in silent
        sends[u] += 1
    assert all(count <= len(nbr[v])-1 for v, count in enumerate(sends))
    # Independent maximum packing of disjoint output pasts.
    pack = 0
    for size in range(1, n+1):
        if not any(all(a & b == 0 for a, b in combinations(subset, 2))
                   for subset in combinations(past, size)):
            break
        pack = size
    assert pack == len(chosen)


def check_unknown(caps, b):
    # Direct comparison of every digit split to all one- and two-site tests.
    def cost(h):
        u = v = 0
        for c in caps:
            u, v = v, max(v, u+h-c)
        return 2*(b-h)+v
    d = [max(b-c, 0) for c in caps]
    goal = max([0]+d+[d[i]+d[j] for i, j in combinations(range(len(d)), 2) if j-i >= 2])
    assert min(cost(h) for h in range(b+1)) == goal
    if len(caps) >= 3:
        m2 = min(caps[i]+caps[j] for i, j in combinations(range(len(caps)), 2) if j-i >= 2)
        h = min(b, m2 - min(caps))
    else:
        h = b
    assert cost(h) == goal


def main():
    full = [3]*7
    left, middle = full[:], full[:]
    left[1] = middle[3] = 1
    costs = [line([(1, 1)]*6, caps, time, 3)
             for caps, time in [(full, 1), (left, 9), (left, 1), (middle, 1)]]
    assert costs == [3, 2, 5, 3]
    print("Seven stations, success exponents:", *costs)
    ch = [line([(inf, inf)] + [(1, 1)]*6, [0]+full, t, 3) for t in range(7)]
    assert ch == [9, 6, 3, 3, 3, 3, 0]
    print("Unknown input, unrestricted sender exponents:", *ch)
    cases = 0
    for n in range(2, 7):
        for b in (1, 2):
            for cap in product(range(b+1), repeat=n-2):
                for t in range(3):
                    for fake in (False, True):
                        delays = [(1, 1)]*(n-1)
                        if fake:
                            delays[0] = (inf, inf)
                        line(delays, (0,)+cap+(0,), t, b)
                        cases += 1
    print("Exhaustive unit-delay path cases:", cases)
    count = 0
    for b in (1, 2, 3):
        for n in range(1, 8):
            for caps in product(range(b+1), repeat=n):
                check_unknown(caps, b)
                count += 1
    print("Unknown input, two-sender deficit tests:", count)
    rng = Random(53611)
    for _ in range(600):
        n = rng.randrange(3, 9)
        b = rng.randrange(1, 8)
        delays = [(rng.randrange(1, 9), rng.randrange(1, 9)) for _ in range(n-1)]
        if rng.randrange(2):
            delays[0] = (inf, inf)
        line(delays, [rng.randrange(b+1) for _ in range(n)], rng.randrange(18), b)
    print("Directed path cases:", 600)
    print("Coherent assignments, source sets:", sum(difference_test(n) for n in range(2, 9)))
    for _ in range(1000):
        n = rng.randrange(3, 10)
        edges = [(rng.randrange(i), i) for i in range(1, n)]
        delays = [(rng.randrange(1, 7), rng.randrange(1, 7)) for _ in edges]
        if rng.randrange(2):
            delays[-1] = (inf, inf)
        check_tree(n, edges, delays, rng.randrange(15), [i for i in range(n) if rng.randrange(3) == 0])
    print("Directed branching trees, silent vertices and nearest-source routing:", 1000)


if __name__ == "__main__":
    main()
