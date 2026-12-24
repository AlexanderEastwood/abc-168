"""Deterministic residue counts. All assertion arithmetic is integral."""
from collections import Counter
from itertools import product
from math import isqrt


def det(s):
    a, b, c = s
    return a*c-b*b


def psd(s):
    return min(s[0], s[2]) >= 0 and det(s) >= 0


def interval(s):
    A, B, C = s
    for a, c in product(range(A+1), range(C+1)):
        lo = isqrt(a*c)
        hi = isqrt((A-a)*(C-c))
        for b in range(max(-lo, B-hi), min(lo, B+hi)+1):
            yield a, b, c


def census(points, d):
    return Counter(tuple(x % d for x in v) for v in points)


def audit(s, d):
    A, B, C = s
    assert psd(s)
    hist = census(interval(s), d)
    low, high = (A-2*d, B, C-2*d), (A+2*d, B, C+2*d)
    m = 0 if len(hist) < d**3 else min(hist.values())
    M = max(hist.values())
    # Use 3.14159 < pi < 3.14160 in the stronger direction.
    if psd(low):
        assert 314160**2*det(low)**3 <= (600000*d**3*m)**2
    assert (600000*d**3*M)**2 <= 314159**2*det(high)**3
    return hist


def move(s, g):
    a, b, c = s
    x, y, z, w = g
    return (a*x*x+2*b*x*y+c*y*y, a*x*z+b*(x*w+y*z)+c*y*w,
            a*z*z+2*b*z*w+c*w*w)


if __name__ == '__main__':
    count = 0
    for a, c in product(range(14), repeat=2):
        h = isqrt(a*c)
        for b in range(-h, h+1):
            for d in (1, 3, 7):
                audit((a, b, c), d)
            count += 1
    assert count == 2198
    print("Intervals at 343, H=13:", count, "each checked at D=1,3,7.")
    for g in ((1, 0, 2, 1), (0, 1, 1, 2), (0, 1, -1, 2)):
        s = (5, -2, 4)
        assert set(interval(move(s, g))) == {move(t, g) for t in interval(s)}
    print("All three interval bijections checked on (5,-2,4).")
    for L, d in ((7, 7), (49, 7), (49, 49), (98, 7)):
        hist = audit((L, 0, L), d)
        m = 0 if len(hist) < d**3 else min(hist.values())
        print("L", L, "D", d, "events", sum(hist.values()), "range", m, max(hist.values()))
        assert audit((L, 0, d), d)[0, 0, 0] == 2*(L//d+1)
        assert len(list(interval((L, 0, 0)))) == L+1
