"""Exact power ordering tests across rational boosts and primitive directions."""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

b, h = 1, 0
for k in range(1, 101):
    b, h = 3*b + 4*h, 2*b + 3*h
    assert b*b - 2*h*h == 1
    if k >= 2:
        assert b < 2*9**(k-1)
print("PASS first 100 unscaled orders versus the universal gap")

norms = {u*u+v*v for u in range(5) for v in range(5) if gcd(u, v) == 1}
tested = 0
sharp = False
for N in sorted(norms):
    groups = defaultdict(list)
    for q in range(2, 121):
        for m in range(1, 121):
            groups[F(1+2*N*m*m, q*q)].append((q, m))
    for a, modes in groups.items():
        if len(modes) < 2:
            continue
        d = next(t for t in range(1, 121) if (a*t*t).denominator == 1)
        C = int(a*d*d)
        assert C % 2
        for (q, m), (s, n) in zip(modes, modes[1:]):
            assert q % d == s % d == 0
            x, y = q//d, s//d
            P, Q = C*x*y - 2*N*m*n, x*n - y*m
            assert P >= 3 and P % 2 and Q > 0 and P*P - 2*N*C*Q*Q == 1
            assert P*x + 2*N*Q*m == y and P*m + C*Q*x == n
            if (N, C) == (1, 1):
                assert x*x - 2*m*m == y*y - 2*n*n == 1
            else:
                assert P >= 5 and s >= 9*q
                sharp |= (q, m, s, n, a, N) == (2, 1, 18, 11, F(3, 4), 1)
            tested += 1
assert sharp
print("PASS", tested, "pairs in bounded searches, including equality in the ratio bound")
