"""Compare all retained partitions, the cycle formula, and actual path schedules."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def partitions(n, word=(), k=0):
    """Restricted growth words. Label zero means omitted."""
    if len(word) == n:
        if k >= 2:
            yield word, k
        return
    for x in range(k+2):
        yield from partitions(n, word+(x,), max(k, x))


def inequalities(n):
    for part, k in partitions(n):
        drop = tuple(i for i in range(n) if not part[i])
        cross = tuple(i for i in range(n) if part[i] and part[(i+1)%n]
                      and part[i] != part[(i+1)%n])
        yield drop, cross, k-1


def demands(u, tests, b):
    """Tightest retained-partition bound for each omitted set."""
    lower = {}
    for drop, cross, mult in tests:
        need = mult*b-sum(u[i] for i in cross)
        if need > lower.get(drop, 0):
            lower[drop] = need
    return lower


def independent(n):
    return [tuple(i for i in range(n) if flags[i])
            for flags in product(range(2), repeat=n)
            if not any(flags[i] and flags[i-1] for i in range(n))]


def formula(u, c, b, sets):
    ell = [max(0, b-ui) for ui in u]
    left = b-sum(ell)
    r = [max(0, b-ci-ell[i-1]-ell[i]) for i, ci in enumerate(c)]
    return (sum(c) >= (len(c)-2)*b and
            all(sum(r[i] for i in group) <= left for group in sets))


def schedules(n, b):
    """Choose an omitted edge independently per bit, up to reordering."""
    for omit in combinations_with_replacement(range(n), b):
        used = [0]*n
        sent = [0]*n
        for skipped in omit:
            for i in range(n):
                if skipped != i:
                    used[i] += 1
                if skipped not in (i, (i-1)%n):
                    sent[i] += 1
        assert sum(used) == (n-1)*b and sum(sent) == (n-2)*b
        yield used, sent


def fits(usage, caps):
    return all(x <= y for x, y in zip(usage, caps))


def exhaustive(n, b):
    limits = list(product(range(b+1), repeat=n))
    tests = list(inequalities(n))
    choices = list(schedules(n, b))
    sets = independent(n)
    good = 0
    for u in limits:
        paths = [sent for used, sent in choices if fits(used, u)]
        lower = demands(u, tests, b)
        for c in limits:
            necessary = (sum(c) >= (n-2)*b and
                         all(sum(c[i] for i in s) >= d for s, d in lower.items()))
            possible = any(fits(sent, c) for sent in paths)
            assert possible == formula(u, c, b, sets) == necessary, (n, b, u, c)
            good += possible
    return len(limits)**2, good


def minimum_cover(u, c, b):
    """Integer dynamic program. Fix the last edge, then close the cycle."""
    best = b+1
    for end in range(max(0, b-u[-1]), b+1):
        costs = {end: end}
        for i in range(len(c)-1):
            nxt = {}
            for prev, cost in costs.items():
                for x in range(max(0, b-u[i], b-c[i]-prev), b-cost+1):
                    nxt[x] = min(nxt.get(x, b+1), cost+x)
            costs = nxt
        for prev, cost in costs.items():
            if prev+end >= b-c[-1]:
                best = min(best, cost)
    return best <= b


def larger():
    rng = Random(16836)
    count = good = 0
    for n in range(3, 12):
        groups = independent(n)
        for _ in range(80):
            b = rng.randint(2, 19)
            u = [b+rng.randint(-max(1, 3*b//n), b//3) for i in range(n)]
            c = [b+rng.randint(-max(1, 4*b//n), b//3) for i in range(n)]
            feasible = minimum_cover(u, c, b)
            assert feasible == formula(u, c, b, groups), (n, b, u, c)
            count += 1
            good += feasible
    return count, good


def complete_example():
    edges = list(combinations(range(4), 2))
    capacity = [1 if i == 0 else 3 for i, j in edges]
    sent = [3, 1, 1, 1]
    b = 3
    count = 0
    for part, k in partitions(4):
        drop = sum(c for c, x in zip(sent, part) if not x)
        cross = sum(u for u, (i, j) in zip(capacity, edges)
                    if part[i] and part[j] and part[i] != part[j])
        assert drop+cross >= (k-1)*b
        count += 1
    assert sum(sent) == 2*b
    twice = [2, 1, 1, 1]
    lhs = (sum(twice)-2)*b
    rhs = (sum((twice[i]+twice[j]-2)*u for u, (i, j) in zip(capacity, edges))
           + sum((2-w)*c for w, c in zip(twice, sent)))
    assert lhs == 9 and rhs == 6
    # One star centered at each triangle vertex attains the new threshold.
    centers = [1, 2, 3]
    used = [sum(h in e for h in centers) for e in edges]
    assert fits(used, capacity)
    assert [2*centers.count(i) for i in range(4)] == [0, 2, 2, 2]
    print("Complete graph, four sites:", count, "unweighted tests pass.")
    print("Mixed test excludes it. Doubled sides:", lhs, rhs)


def mixed_effects():
    # Exact contractions on six identical pairs (3|00> + 4|11>)/5.
    # Use positive block effects V V^T / trace(V V^T), allowing negative entries.
    rng = Random(168361)
    edges = list(combinations(range(4), 2))
    terms = []
    for bits in product((0, 1), repeat=len(edges)):
        coeff = prod(3+x for x in bits)
        local = [sum(x << k for k, x in enumerate(
            bit for bit, edge in zip(bits, edges) if i in edge)) for i in range(4)]
        terms.append((coeff, local))
    diag = [prod(3+((i >> k) & 1) for k in range(3)) for i in range(8)]
    count = 0
    for _ in range(8):
        matrices, traces, probs = [], [], []
        for _ in range(4):
            v = [[rng.randrange(-3, 4) for k in range(3)] for i in range(8)]
            mat = [[sum(x*y for x, y in zip(a, b)) for b in v] for a in v]
            tr = sum(mat[i][i] for i in range(8))
            matrices.append(mat)
            traces.append(tr)
            full = Fraction(sum(d*mat[i][i] for i, d in enumerate(diag)), tr*7**3)
            half = Fraction(sum(d*d*mat[i][i] for i, d in enumerate(diag)), tr*5**6)
            probs.append({1: half, 2: full})
        joint = Fraction(sum(a*b*prod(m[i][j] for m, i, j in zip(matrices, x, y))
                             for a, x in terms for b, y in terms),
                         5**12*prod(traces))
        assert 0 <= joint <= 1
        for weights in product((1, 2), repeat=4):
            # Retain the sharper trace factor (7/5) per full endpoint.
            trace_factor = Fraction(7, 5)**(3*weights.count(2))
            assert joint**2 <= trace_factor**2*prod(
                probs[i][w]**w for i, w in enumerate(weights))
            count += 1
    print("Exact mixed product comparisons:", count)


def main():
    complete_example()
    mixed_effects()
    total = feasible = 0
    for n, max_b in [(3, 4), (4, 2), (5, 2), (6, 1), (7, 1)]:
        for b in range(1, max_b+1):
            a, f = exhaustive(n, b)
            total += a
            feasible += f
    print("All retained partitions + total, cycle test and path schedules agree.")
    print("Exhaustive integer budgets:", total, "feasible:", feasible)
    a, f = larger()
    print("Seeded cycle test vs integer dynamic program:", a, "feasible:", f)
    assert formula([1]*4, [0, 0, 1, 1], 1, independent(4))
    assert not formula([100]*4, [0, 100, 0, 100], 1, independent(4))
    print("Square, one coherent bit: adjacent silence feasible, opposite excluded.")


if __name__ == "__main__":
    main()
