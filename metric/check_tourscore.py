"""Finite checks for tourscore.md. No third-party dependencies."""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def pair(a, b):
    return min((a % 7, b % 7), (-a % 7, -b % 7))


def line(x):
    a, b = x
    return b * pow(a, -1, 7) % 7 if a else 7


def follow(x):
    a, b = x
    return pair(a, 2*a+b), pair(b, a+2*b), pair(b, 2*b-a)


def tour():
    states = []
    x = (1, 3)
    for letter in "AABBACCCABAAAACBBBCCCCBB":
        states.append(x)
        x = follow(x)["ABC".index(letter)]
    assert x == states[0] and len(set(states)) == 24
    assert Counter(map(line, states)) == {i: 3 for i in range(8)}
    assert (states[2], states[3], states[7]) == ((1, 0), (0, 1), (0, 3))
    return states


def witness(s):
    # c = 2cos(2pi/7) is the unique positive zero of this cubic.
    def poly(x):
        return x**3 + x**2 - 2*x - 1

    lo, hi = F(1246979, 10**6), F(124698, 10**5)
    assert poly(lo) < 0 < poly(hi)
    cosines = {1: (lo, hi), 2: (lo**2-2, hi**2-2),
               3: (lo**3-3*hi, hi**3-3*lo)}

    def overlap(x, y):
        det = (x[0]*y[1]-x[1]*y[0]) % 7
        if not det:
            return (F(x == y),)*2
        k = (2*pow(det, -1, 7)) % 7
        a, b = cosines[min(k, 7-k)]
        assert -2 < a < b < 2
        return (2-b)/7, (2-a)/7

    lower = upper = F(0)
    for x, y in zip(s, s[1:]+s[:1]):
        p, q = overlap(x, s[2])
        a, b = overlap(y, s[3])
        c, d = overlap(y, s[7])
        lower += p*a+(1-q)*c
        upper += q*b+(1-p)*d
    assert F(41061, 100000) < lower/24 < upper/24 < F(41063, 100000)
    print("One stored bit, second input erased: 0.41061 < score < 0.41063")


def spacing(s):
    paths = {x: {x} for x in s}
    totals = []
    for steps in range(1, 6):
        paths = {x: {z for y in paths[x] for z in follow(y)} for x in s}
        totals.append(sum(map(len, paths.values())))
        if steps == 1:
            assert {x for x in s if (0, 1) in paths[x]} == {(0, 1), (1, 0)}
        if steps <= 3:
            c = Counter(line(x) for x in s if (1, 4) in paths[x])
            assert max(c.values()) < 3
        if steps == 4:
            missing = {(x, y) for x in s for y in s if y not in paths[x]}
            assert missing == {(x, x) for x in s if line(x) in (4, 5)}
            for a, b in s:
                det = b - 4*a
                orbit = {pair(a+j*det, b+4*j*det) for j in range(7)}
                assert len(orbit) == (7 if det % 7 else 1)
            assert all(y in paths[x] for x in s for y in s
                       if line(y) == (line(x)+1) % 8)
    assert totals == [60, 150, 360, 570, 576]
    print("Ordered pairs reachable at exactly 1 to 5 moves:", *totals)


def blocks():
    # Exhaust all eight feedback schedules through four trials using basis
    # labels. The independent trits within each basis are implicit.
    for flags in product((False, True), repeat=3):
        groups = [sum(flags[:j]) for j in range(4)]
        choices = list(product(range(8), repeat=groups[-1]+1))
        histories = [tuple(word[g] for g in groups) for word in choices]
        assert len(set(histories))*3**4 == 24**(1+sum(flags))*3**(3-sum(flags))
        for t in range(4):
            exposed = [j for j in range(t) if flags[j]]+[t]
            counts = Counter(tuple(h[j] for j in exposed) for h in histories)
            assert len(counts) == 8**len(exposed) and len(set(counts.values())) == 1
    print("Four trials, all 8 report schedules: independent bases across blocks")


if __name__ == "__main__":
    states = tour()
    witness(states)
    spacing(states)
    blocks()
