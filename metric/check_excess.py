"""Exact checks of the hierarchy with both sender and edge prices.

Each comparison is checked BEFORE bounding the boundary traces by dimensions.
Nonintegral powers are enclosed by rational intervals using integer powers.
This tests the scalar probability inequality, not the operator-space lemmas.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import prod
from random import Random


def hierarchy(edges, a, w):
    """Kruskal oracle for the intervals, returning the true pair meeting times."""
    n = len(a)
    length = [a[i]+a[j]+v for (i, j), v in zip(edges, w)]
    last = max(length)+1
    groups = {frozenset((i,)): t for i, t in enumerate(a)}
    durations, meet = {}, [None]*len(edges)
    mst = 0
    for e in sorted(range(len(edges)), key=length.__getitem__):
        x, y = edges[e]
        left = next(s for s in groups if x in s)
        right = next(s for s in groups if y in s)
        if left == right:
            continue
        t = length[e]
        mst += t
        for group in (left, right):
            durations[group] = t-groups.pop(group)
        groups[left | right] = t
        for f, (i, j) in enumerate(edges):
            if (i in left and j in right) or (i in right and j in left):
                assert meet[f] is None
                meet[f] = t
    full = frozenset(range(n))
    durations[full] = last-groups.pop(full)
    assert not groups and all(t >= 0 for t in durations.values())
    assert sum(durations.values()) == last+mst-sum(a)
    for e, (i, j) in enumerate(edges):
        assert meet[e] == last-sum(d for g, d in durations.items() if i in g and j in g)
        assert max(a[i], a[j]) < meet[e] <= length[e]
    return last, durations, meet


def cmul(z, y):
    """Gaussian integer product, avoiding floating point."""
    r, s = z
    a, b = y
    return r*a-s*b, r*b+s*a


def sq(z):
    return z[0]**2+z[1]**2


def local_test(edges, amps, vec):
    """Rank-one projectors. Resolve boundary indices and keep internal coherence."""
    norms = [sum(map(sq, row)) for row in vec]
    incident = [[e for e, pair in enumerate(edges) if i in pair]
                for i in range(len(vec))]

    @lru_cache(None)
    def coefficients(block):
        touched = sorted({e for i in block for e in incident[i]})
        inside = [e for e in touched if set(edges[e]) <= block]
        boundary = [(e, next(i for i in edges[e] if i in block))
                    for e in touched if e not in inside]
        rows = {}
        for bits in product((0, 1), repeat=len(touched)):
            x = dict(zip(touched, bits))
            key = tuple(x[e] for e, _ in boundary)
            z = (prod(amps[e][x[e]] for e in inside), 0)
            for i in block:
                ix = sum(x[e] << j for j, e in enumerate(incident[i]))
                z = cmul(z, vec[i][ix])
            u, v = rows.get(key, (0, 0))
            rows[key] = u+z[0], v+z[1]
        den = prod(norms[i] for i in block)*prod(amps[e][2]**2 for e in inside)
        return boundary, [(key, sq(value)) for key, value in rows.items()], den

    def value(block, weights):
        boundary, rows, den = coefficients(block)
        # Each endpoint triple contains two numerators and a common denominator.
        probs = [weights[e, i] for e, i in boundary]
        num = sum(s*prod(p[x] for p, x in zip(probs, key)) for key, s in rows)
        return Fraction(num, den*prod(p[2] for p in probs))

    return value


@lru_cache(None)
def lower(num, den, k):
    """Round (num/den)^(2k) down to a multiple of 2^-32, with a certificate."""
    u, v = k.numerator*2, k.denominator
    scale = 1 << 32
    target = num**u * scale**v
    factor = den**u
    lo, hi = 0, scale+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**v * factor <= target:
            lo = mid
        else:
            hi = mid
    assert lo**v * factor <= target < (lo+1)**v * factor
    return lo, scale


def check(edges, a, w, amps, value, asymmetric):
    last, durations, meet = hierarchy(edges, a, w)
    weights = {}
    charge = 0
    for e, (i, j) in enumerate(edges):
        t = meet[e]
        x, y = t-a[i], t-a[j]
        delta = max(0, t-a[i]-a[j])
        if asymmetric:
            k, h = Fraction(x-delta, x), Fraction(1)
        else:
            k = h = Fraction(x+y-delta, x+y)
        assert 0 <= k <= 1 and 0 <= h <= 1
        assert k*x+h*y == min(t, x+y)
        charge += delta
        for site, exponent in ((i, k), (j, h)):
            assert sum(d for g, d in durations.items() if site in g
                       and not set(edges[e]) <= g) == t-a[site]
            u, v, den = amps[e]
            if exponent == 1:
                weights[e, site] = (u*u, v*v, den*den)
            else:
                m, scale = lower(u, den, exponent)
                n, same = lower(v, den, exponent)
                assert same == scale
                weights[e, site] = (m, n, scale)
    assert charge <= sum(w)
    p = value(frozenset(range(len(a))), {})
    assert 0 < p <= 1
    # All coefficients are nonnegative squared magnitudes, so lower bounds
    # on unnormalized dressed boundary entries give a lower bound on the RHS.
    rhs = prod(value(g, weights)**d for g, d in durations.items() if d)
    assert p**last <= rhs, (a, w)
    return charge, meet


def main():
    # At time five, two groups merge with one deficit and three excess pairs.
    # Threshold 1/2 produces all three binary outer pair types in one merger.
    # Both children also retain links to station four.
    edges = list(combinations(range(4), 2)) + [(0, 4), (2, 4)]
    base = (1, 3, 1, 3, 5)
    prices = (0, 3, 1, 1, 0, 0, 3, 3)
    rng = Random(380168)
    costs = [(base, prices)]
    for _ in range(55):
        costs.append((tuple(rng.randint(1, 6) for _ in base),
                      tuple(rng.randint(0, 8) for _ in edges)))
    count = charged = 0
    for _ in range(3):
        amps = [rng.choice(((3, 4, 5), (4, 3, 5), (5, 12, 13), (15, 8, 17)))
                for _ in edges]
        assert all(u*u+v*v == d*d for u, v, d in amps)
        vec = [[(rng.randrange(-3, 4), rng.randrange(-3, 4))
                for _ in range(1 << sum(i in e for e in edges))] for i in range(5)]
        value = local_test(edges, amps, vec)
        for a, w in costs:
            for mode in (False, True):
                charge, meet = check(edges, a, w, amps, value, mode)
                if a == base and w == prices:
                    assert meet == [4, 5, 5, 5, 5, 4, 9, 9]
                    types = {(2*a[i] <= t, 2*a[j] <= t)
                             for (i, j), t in zip(edges, meet)
                             if t == 5 and t > a[i]+a[j]}
                    assert types == {(True, True), (True, False), (False, True)}
                    assert charge == 11
                count += 1
                charged += charge > 0
    print("Complex local projectors, rational Schmidt amplitudes:", count)
    print("Comparisons with a positive excess charge:", charged)
    print("Dressing choices: equal scaling and asymmetric reduction")
    print("Mixed merger: one deficit, all three binary excess types, two surviving links")


if __name__ == '__main__':
    main()
