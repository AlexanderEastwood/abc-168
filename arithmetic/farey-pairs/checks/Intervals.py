"""Test all the interval boxes independently using rational shifted tents.
Also check the crossing construction at four different prime scales.
"""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from PairAttack import CASES, PAIR, L, expansion, value, require, shift, prime, reversal

GRID = [Q(i, 64) for i in (640, 704, 736, 752, 760, 764, 766, 767, 768)]


def lower(terms, a, b):
    v = Q(0)
    for p, w, c in terms:
        x, y = (a, b) if c > 0 else (b, a)
        v += c * max(0, min((p-1)*(x-L*w), (L+shift(p))*w-y))/p
    return v


def check_boxes():
    for rs in CASES:
        terms = tuple(expansion(PAIR, rs))
        bounds = [lower(terms, a, b) for a, b in zip(GRID, GRID[1:])]
        require(min(bounds) > 0, (rs, bounds))
        print(rs, "least lower bound over eight boxes =", min(bounds))
        print("  combined last two boxes give", lower(terms, GRID[-3], GRID[-1]))
        print("  H(11.50) =", value(terms, Q(23, 2)))
    require(lower(tuple(expansion(PAIR, CASES[-1])), GRID[-3], GRID[-1]) < 0,
            "coarse subdivision unexpectedly succeeded")


def check_large():
    for q in (127, 131, 257, 1009):
        pair = (11, q)
        core = tuple(expansion(pair, ()))
        a, b = Q(53, 5), Q(53, 5)*shift(q)
        va, vb = value(core, a), value(core, b)
        require(va > 0 > vb, (q, va, vb))
        rho = a+(b-a)*va/(va-vb)
        require(a < rho < Q(107, 10) and value(core, rho) == 0, (q, rho))
        candidates = [r for r in range(q+1, q+200) if prime(r)]
        require(len(candidates) >= 5, q)
        for size in range(1, 6):
            rs = tuple(candidates[:size])
            z = rho * prod(shift(r) for r in rs)
            require(z <= Q(114, 10), z)
            reversal(pair, rs, z)
        print(pair, "root =", rho, "sizes 1 through 5 reverse for prefixes of", candidates[:5])


if __name__ == "__main__":
    check_boxes()
    check_large()
    print("PASS")
