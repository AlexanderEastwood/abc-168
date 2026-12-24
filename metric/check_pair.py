"""Exact launch separation checks, including irrational and rational designs."""
from fractions import Fraction as F
from math import gcd

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# h_n*(sqrt(2)-1) = (1-(3-2sqrt(2))^n)/2 modulo 1.
# Store the integer coefficients of 1 and sqrt(2) separately.
A, B = 1, 0
last, h = -1, 0
for n in range(250):
    assert A*A-2*B*B == 1 and A > 0 and B <= 0
    assert -B == 2*h and (1-A+2*h) % 2 == 0
    assert gcd(last, h) == 1
    A, B = 3*A-4*B, 3*B-2*A
    last, h = h, 6*h-last
assert F(11, 8)**2 < 2 < F(3, 2)**2
print("PASS first 250 exact irrational congruences and strict gap at 3/8")

for b in range(1, 257):
    prev, curr = 0, 1 % b
    for n in range(1, b*b+2):
        if curr == 0:
            break
        prev, curr = curr, (6*curr-prev) % b
    else:
        raise AssertionError("No return to zero")
    assert curr == 0
print("PASS missed modes for all reduced denominators through 256")

# Independent finite prefixes, evaluated exactly on a rational placement grid.
# Here x = 4 * separation modulo 1.
for depth in (1, 2, 3, 4):
    denom = 20000
    best = 0
    for x in range(denom):
        d = denom
        y, z = 0, x
        for _ in range(depth):
            d = min(d, z, denom-z)
            y, z = z, (6*z-y) % denom
        best = max(d, best)
    print("prefix", depth, "grid maximum distance", F(best, denom))
    assert best == (10000, 8571, 8333, 8292)[depth-1]

seq = [0, 1]
for _ in range(100):
    seq.append(6*seq[-1]-seq[-2])
for n in range(1, 101):
    r = F(seq[n-1], 2*(seq[n]+1))
    x = F(1, 2)+r
    assert max(abs((a*x % 1)-F(1, 2)) for a in seq[1:n+1]) == r
    if n == 2:
        assert x/4 == F(1, 7)
    if n == 3:
        assert 1-x == F(5, 12)
print("PASS 100 finite placements, including a seventh of a turn for two modes")
