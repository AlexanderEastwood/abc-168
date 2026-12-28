"""Rational stress checks at the largest size guaranteed to permit a reversal."""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import prod
sys.path.insert(0, str(Path(__file__).resolve().parent))
from PairAttack import prime, density, shift, expansion, value, reversal, piecewise, require


def check(q):
    require(prime(q), q)
    pair = (11, q)
    n = q//20
    rs = tuple(r for r in range(q+1, q+10000) if prime(r))[:n]
    require(len(rs) == n, q)
    core = tuple(expansion(pair, ()))
    a, b = F(53, 5), F(53, 5)*shift(q)
    va, vb = value(core, a), value(core, b)
    rho = a+(b-a)*va/(va-vb)
    require(value(core, rho) == 0, (q, "root"))
    z = rho*prod(shift(r) for r in rs)
    start = z*density(rs)
    require(F(211, 20) < start < rho < z < F(57, 5), (q, "window"))
    require(value(core, start) > 0 and value(core, z) < 0, (q, "signs"))
    # The fully shifted argument is rho. Other terms are nonpositive by
    # piecewise affinity, and the empty shift gives a strictly negative term.
    require(all(v < 0 for x, v in piecewise(core) if rho < x <= z), (q, "base knots"))
    if n <= 10:
        reversal(pair, rs, z)
    print("q", q, "size", n, "strict start and shifted range pass",
          "full sum checked" if n <= 10 else "all base knots checked")


if __name__ == "__main__":
    for q in (127, 131, 139, 149, 157, 163, 179, 181, 191, 199, 211, 229, 257, 509, 1009, 5003):
        check(q)
    print("PASS")
