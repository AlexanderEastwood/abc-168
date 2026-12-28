"""Independent, standard-library check of the score-window transition.

Run python3 -IB -S GrowthAttack.py. The interval sweep uses exact fractions.
The integer crossing routine rounds outwards and rejects every ambiguity.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod, factorial
from collections import defaultdict


L, U, THRESHOLD = Q(19, 2), Q(12), Q(19, 24)


def require(ok, details):
    if not ok:
        raise ArithmeticError(details)


def primes(stop):
    sieve = bytearray([1]) * (stop + 1)
    for p in range(2, isqrt(stop) + 1):
        if sieve[p]:
            span = (stop - p*p) // p + 1
            sieve[p*p::p] = bytes(span)
    return tuple(i for i in range(2, stop + 1) if sieve[i])


def f(r):
    return Q((r-1)**2 * (r+1), r**3)


def w(r):
    return Q(r, r-1)


def subsets(s):
    for n in range(len(s)+1):
        yield from combinations(s, n)


def profile(q, s):
    """Expand every shifted tent, then sweep the jumps in its derivative."""
    changes = defaultdict(Q)
    changes[Q(0)] = changes[L] = changes[U] = Q(0)
    for a, b, sign in ((11, q, 1), (q, 11, -1)):
        pool = (b,) + s
        for chosen in subsets(pool):
            t = prod((w(r) for r in chosen), start=Q(1))
            mass = prod(Q(1, r+1) if r in chosen else Q(r*(r-3), r*r-1)
                        for r in pool)
            c = sign * mass / (a**6 - a**4)
            changes[t*L] += c * Q(a-1, a)
            changes[t*(L+Q(1, a-1))] -= c
            changes[t*(L+w(a))] += c / a
    last, height, slope = Q(0), Q(0), Q(0)
    for point in sorted(changes):
        if point > U:
            break
        height += slope * (point-last)
        slope += changes[point]
        last = point
        yield point, height


def kernel(q, x):
    """Evaluate unshifted H_1 directly, avoiding the derivative sweep."""
    def arm(a, b):
        def tent(t):
            return max(0, min((a-1)*(x-L*t), (L+w(a))*t-x)) / Q(a)
        return (b*(b-3)*tent(1)+(b-1)*tent(w(b))) / ((b*b-1)*(a**6-a**4))
    return arm(11, q)-arm(q, 11)


def crossing(pool, q):
    """First consecutive prime block with F at most 19/24."""
    unit = 1 << 120
    lo = hi = unit
    size = 0
    for p in pool:
        if p <= q:
            continue
        n, d = (p-1)**2 * (p+1), p**3
        lo, hi = lo*n//d, (hi*n+d-1)//d
        size += 1
        if 24 * hi <= 19 * unit:
            return size, p
        require(24 * lo > 19 * unit, ("unresolved rounding", q, p))
    raise ArithmeticError(("insufficient primes", q))


def controls(pool):
    for q, n in ((13, 2), (17, 3), (19, 4)):
        s = tuple(p for p in pool if p > q)[:n]
        F = prod(map(f, s))
        require(F > THRESHOLD, ("no score room", q, s))
        graph = list(profile(q, s))
        require(graph[:2] == [(0, 0), (L, 0)] and graph[-1][0] == U, "coverage")
        require(all(y > 0 for x, y in graph[2:]), ("control lost", q, s))
        count = 0
        for sub in subsets(s):
            if not sub or sub == s:
                continue
            D = prod(map(f, sub))
            require(any(y < 0 and x < U and D*x > L and kernel(q, D*x) > 0
                        for x, y in profile(q, sub)), ("proper subblock", q, sub))
            count += 1
        print("Small-q control", q, s, "F =", F, "positive profile on (9.5,12],",
              count, "proper subblock tests")
    # A nonnegative endpoint alone can hide a negative interval.
    g = dict(profile(13, (17,)))
    require(g[U] > 0 and min(g.values()) < 0, "endpoint trap")


def bounds():
    require(w(131)*Q(12, 1)/Q(115, 10) < Q(12, 1)/Q(114, 10), "prefix overshoot")
    require(Q(130, 128)*(Q(23, 19)-1) < Q(1, 4), "continuation budget")
    require(8*Q(1, 131) < Q(7, 114) and Q(114, 7) < 17, "minimum selections")
    ratio = Q(10, 9)**7/40
    cost = Q(240*(17*9)**7, 10**7 * 4**9 * factorial(9)) * Q(4, 3)
    require(ratio < Q(1, 4) and cost < 1, "independent prefix bound")
    print("First-prefix argument, relative positive contribution bounded by", cost)


if __name__ == "__main__":
    pool = primes(300000)
    controls(pool)
    bounds()
    print("q, first infeasible size, last prime")
    for q in (127, 131, 211, 503, 1009, 3001, 10007, 20011):
        require(q in pool, ("nonprime", q))
        print(q, *crossing(pool, q))
    print("PASS")
