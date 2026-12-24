"""Bound the two lowest nonuniform curl orders on the primitive square torus."""
from fractions import Fraction as F
from math import gcd

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def rate(S, N, q, m):
    return 2 * (F(S) + N * m * m) / (q * q)


lo, hi = F(38, 77), F(20, 39)
assert hi * 17 / 2 < 5
norms = {x*x + y*y for x in range(3) for y in range(3)
         if gcd(x, y) == 1 and x*x + y*y <= 4}
assert norms == {1, 2}
rows = []
for Q in range(3, 18):
    assert 8*Q + 8 > F(Q*Q - 4, 2)
    for q in range(2, Q):
        for N in norms:
            for m in range(1, 5):
                for delta in range(1, 5):
                    if N * m * delta > 4:
                        continue
                    M, rem = divmod(Q*m + delta, q)
                    if rem:
                        continue
                    S = F(N*delta*(2*Q*m + delta), Q*Q - q*q)
                    assert M > m and rate(S, N, q, m) == rate(S, N, Q, M)
                    if lo <= S <= hi:
                        rows.append((S, q, Q, N, m, M))

assert sorted(rows) == [(lo, 2, 9, 2, 1, 5), (F(1, 2), 3, 17, 1, 2, 12),
                        (hi, 4, 17, 1, 2, 9)]
print("S q Q N m M a")
for S, q, Q, N, m, M in sorted(rows):
    print(S, q, Q, N, m, M, rate(S, N, q, m))
print("PASS complete closed interval and sharp endpoints")

for N, a, pair in [(1, F(1, 4), [(2, 0), (6, 2)]),
                   (F(1, 25), F(3, 25), [(3, 1), (5, 5)]),
                   (1, F(1, 3), [(3, 1), (27, 11)])]:
    assert all(rate(F(1, 2), N, q, m) == a for q, m in pair)
print("PASS uniform, cover and alternative boost examples")
