"""Exact finite audit for the 7/17 prime swap. Run python3 -IB -S PairAttack.py.

No Lean exports, floating point, sampling or dependencies outside Python's
standard library. Expand all shifted tents and test every affine breakpoint.
This script checks profile inequalities. The transfer to graph walks needs
the prime-density and signed-average arguments in the mathematical proof.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod

L, U, CUT = Q(19, 2), Q(12), Q(113, 10)
PAIR = (7, 17)
CASES = ((19, 23, 29), (19, 23, 47, 53), (19, 23, 59, 61, 67))


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def prime(r):
    return r >= 2 and all(r % i for i in range(2, isqrt(r) + 1))


def density(rs):
    return prod((Q(r - 1, r) * Q(r*r - 1, r*r) for r in rs), start=Q(1))


def shift(r):
    return Q(r, r - 1)


def subsets(rs, lower=0, upper=None):
    for n in range(lower, len(rs) + 1 if upper is None else upper):
        yield from combinations(rs, n)


def expansion(pair, rs):
    """Generate terms (prime, scale, signed coefficient) of the unnormalized H.
    The other arm's prime is one more possible shift in each expansion.
    """
    p, q = pair
    require(p < q and all(r > q for r in rs) and len(set(rs)) == len(rs)
            and all(prime(r) for r in pair + rs), ("support", pair, rs))
    for a, b, sign in ((p, q, 1), (q, p, -1)):
        pool = (b,) + rs
        for chosen in subsets(pool):
            scale = prod((shift(r) for r in chosen), start=Q(1))
            mass = prod(Q(1, r + 1) if r in chosen else Q(r * (r - 3), r*r - 1)
                        for r in pool)
            yield a, scale, sign * mass / (a**6 - a**4)


def value(terms, x):
    total = Q(0)
    for a, scale, c in terms:
        dx = x - L * scale
        if 0 < dx < scale * shift(a):
            total += c * min((a - 1) * dx, scale * shift(a) - dx) / a
    return total


def piecewise(terms):
    points = {L, CUT, U}
    for a, scale, _ in terms:
        for off in (Q(0), Q(1, a - 1), shift(a)):
            x = scale * (L + off)
            if L < x < U:
                points.add(x)
    return [(x, value(terms, x)) for x in sorted(points)]


def target(rs):
    r = min(rs)
    return {19: Q(1199, 100), 23: Q(1183, 100), 29: Q(117, 10)}.get(r, Q(1149, 100))


def reversal(pair, rs, x):
    y = x * density(rs)
    c = 2 / density((3,) + pair)
    require(c < L < y < x < U, ("window", pair, rs, y, x))
    # At this target the starting tail's desired density is c/y.
    require(0 < c/y < 1, ("unreachable density", pair, rs))
    before = value(expansion(pair, ()), y)
    after = value(expansion(pair, rs), x)
    require(after < 0 < before, ("failed signs", pair, rs, y, x, before, after))
    return before, -after


def full_case(rs):
    terms = tuple(expansion(PAIR, rs))
    graph = piecewise(terms)
    require(graph[0] == (L, 0), ("left endpoint", rs))
    require(all(v > 0 for _, v in graph[1:]), ("nonpositive knot", rs))
    upper = [(x, v) for x, v in graph if x >= CUT]
    require(all(v > w for (_, v), (_, w) in zip(upper, upper[1:])),
            ("not strictly decreasing above 11.3", rs))
    # Test nonvacuity independently of the proper subsets.
    x = Q(23, 2)
    y = x * density(rs)
    require(L < y < x < U and value(expansion(PAIR, ()), y) > 0
            and value(terms, x) > 0, ("full block start", rs))
    witnesses = [reversal(PAIR, sub, target(sub))
                 for sub in subsets(rs, 1, len(rs))]
    require(len(witnesses) == 2**len(rs)-2, "subset count")
    print("Block", rs, "F =", density(rs), "pieces checked =", len(graph)-1)
    print("  minimum on [11.3,12] at 12, H(12) =", graph[-1][1])
    print("  proper witnesses =", len(witnesses), "least absolute sign margin =",
          min(min(v, w) for v, w in witnesses))


def controls():
    # The pair 19,23 is a smaller blocker in the original comparison.
    s = (19, 23)
    g = piecewise(tuple(expansion((7, 11), s)))
    require(g[0] == (L, 0) and all(v > 0 for _, v in g[1:]), "7/11 control")
    _, margin = reversal(PAIR, s, target(s))
    print("19*23 blocks for 7/11, but for 7/17 H(11.99) =", -margin)
    # Reusing one final target fails even for a proper singleton.
    start = Q(1199, 100) * density((23,))
    require(value(expansion(PAIR, ()), start) < 0, "common target unexpectedly worked")
    print("11.99 fails the initial sign for singleton 23.")
    # Endpoint positivity without whole-window control would certify a false blocker.
    pair, rs = (11, 13), (17,)
    h12 = value(expansion(pair, rs), U)
    require(h12 > 0, "endpoint control")
    before, margin = reversal(pair, rs, Q(23, 2))
    print("11/13 with 17 has H(12) =", h12, "yet H(11.5) =", -margin,
          "and initial K =", before)


if __name__ == "__main__":
    require(2 / density((3, 7, 11)) == Q(456533, 102400), "baseline normalization")
    print("7/17 score constant", 2 / density((3,) + PAIR))
    for block in CASES:
        full_case(block)
    controls()
    print("PASS")
