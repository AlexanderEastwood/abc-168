"""Exact checks of primitive linear encodings on the (q, m/2) lattice."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def multiply(M, N):
    a, b, c, d = M
    e, f, g, h = N
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)


def apply(M, z):
    a, b, c, d = M
    x, y = z
    return (a*x + b*y, c*x + d*y)


def matrix(word):
    step = {"A": (1, 1, 0, 1), "B": (1, 1, 2, 1), "C": (1, 0, 2, 1)}
    M = (1, 0, 0, 1)
    for letter in word:
        M = multiply(M, step[letter])
    return M


T = (3, 8, 1, 3)
WORDS = {w: matrix(w) for w in ("BB", "AAC", "ACA", "CAA", "ACC", "CAC", "CCA")}
COVER = (
    ("AAC", (1, 1)), ("AAC", (3, 1)), ("ACA", (4, 3)),
    ("ACC", (1, 3)), ("ACC", (1, 5)), ("ACC", (5, 3)),
    ("CAA", (2, 5)), ("CCA", (1, 9)), ("CCA", (2, 1)),
)


def form(W, z):
    x, y = z
    u, v = apply(W, z)
    return x*v - y*u


def check_seed(W, z):
    x, y = z
    assert min(z) > 0 and gcd(x, y) == 1 and y % 2 == 1
    u, v = apply(W, z)
    S = (x, u - 3*x, y, v - 3*y)
    assert multiply(S, T) == multiply(W, S)
    return form(W, z)


def record(z, s, r):
    # X is the preferred unit. Otherwise use Y and the reciprocal slope.
    x, y = z
    chart = int(x % 7 == 0)
    if chart:
        x, y = y, x
    assert x % 7
    return (chart, y*pow(x, -1, 7**r) % 7**r, min(x % 7**s, -x % 7**s))


def representative(state):
    chart, slope, scale = state
    return (slope*scale, scale) if chart else (scale, slope*scale)


def universe(s, r):
    return {(chart, slope, scale)
            for chart in (0, 1)
            for slope in range(0, 7**r, 7 if chart else 1)
            for scale in range(1, 7**s//2 + 1) if scale % 7}


def orbit(W, z, s, r):
    first = record(z, s, r)
    seen = {first}
    while True:
        z = tuple(v % 7**r for v in apply(W, z))
        label = record(z, s, r)
        if label in seen:
            assert label == first
            return seen
        seen.add(label)


def off_axis(label):
    return label[1] % 7 != 0


def check_counts(s, r):
    states = universe(s, r)
    assert len(states) == 24 * 7**(s + r - 2)
    assert sum(map(off_axis, states)) == 18 * 7**(s + r - 2)
    fixed_count = (8 + 12*(r-s))*7**(s-1)
    expected = (9 if r > s else 8)*7**(s-1)
    capacity = (2 if r > s else 3)*7**(r-1)
    generic_hits = Counter()
    for W in WORDS.values():
        assert all(t % 7 for t in W)
        a, b, c, d = W
        assert a+d == 6 and a*d-b*c == 1
        pending = states.copy()
        count = 0
        while pending:
            start = pending.pop()
            z = representative(start)
            labels = orbit(W, z, s, r)
            k, D = 0, form(W, z)
            while k < r-s and D % 7 == 0:
                k += 1
                D //= 7
            assert len(labels) == 3 * 7**(r - 1 - k)
            assert sum(map(off_axis, labels)) <= capacity
            if r > s:
                if k == 0:
                    assert sum(map(off_axis, labels)) == 2 * len(labels)//3
                    generic_hits.update(labels)
                else:
                    assert all(map(off_axis, labels))
            assert labels - {start} <= pending
            pending.difference_update(labels)
            count += 1
        assert count == fixed_count
    if r > s:
        # Sampling every generic cycle with equal probability.
        assert set(generic_hits) == states
        assert all(n in (4, 5) if off_axis(v) else n == 7
                   for v, n in generic_hits.items())
        weight = sum(generic_hits.values())
        N = len(states)
        variation = Fraction(sum(abs(N*n - weight) for n in generic_hits.values()),
                             2*N*weight)
        assert variation == Fraction(1, 12)
        hits = Counter()
        for name, z in COVER:
            W = WORDS[name]
            D = check_seed(W, z)
            assert D % 7 and abs(D) <= 41
            for scale in range(1, 7**s, 7):
                # Residue representatives. Primitive positive lifts exist by CRT.
                hits.update(orbit(W, (scale*z[0], scale*z[1]), s, r))
        assert set(hits) == states
        assert all(hits[v] == 1 for v in states if off_axis(v))
    print((s, r), "states", len(states), "one word", fixed_count, "mixed", expected)


def parity_ok(name, n):
    if name == "BB":
        return n % 8 in (2, 6)
    if name.count("A") == 2:
        return n % 16 in (4, 12, 14)
    return n % 8 == 7


def lower_bound(label):
    # Every realizing seed must pass these congruences, regardless of its size.
    z = representative(label)
    candidates = []
    for name, W in WORDS.items():
        D = form(W, z)
        modulus = 49 if D % 7 == 0 else 7
        candidates.extend(abs(n) for n in range(-41, 42)
                          if (n-D) % modulus == 0 and parity_ok(name, n)
                          and gcd(n, 15) == 1)
    return min(candidates, default=42)


def check_indices():
    lower = {label: lower_bound(label) for label in universe(1, 2)}
    upper = {}
    for name, W in WORDS.items():
        for x, y in product(range(16), range(1, 16, 2)):
            assert parity_ok(name, form(W, (x, y)))
        # Search only for witnesses. No lower bound depends on a search box.
        for x, y in product(range(1, 14), range(1, 14, 2)):
            if gcd(x, y) != 1:
                continue
            cost = abs(check_seed(W, (x, y)))
            if cost <= 41:
                for label in orbit(W, (x, y), 1, 2):
                    upper[label] = min(upper.get(label, 42), cost)
    assert lower == upper
    assert lower[record((52, 9), 1, 2)] == 41
    counts = Counter(lower.values())
    assert counts == {1: 49, 2: 56, 4: 42, 7: 2, 14: 6, 17: 7, 28: 2, 41: 4}
    reached = 0
    for cap in sorted(counts):
        reached += counts[cap]
        print("max index", cap, "reachable", reached)


if __name__ == "__main__":
    for r in range(1, 4):
        for s in range(1, r+1):
            check_counts(s, r)
    check_indices()
