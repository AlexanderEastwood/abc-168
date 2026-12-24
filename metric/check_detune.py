"""Exact gap tests for axial and tilted curl resonances."""
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def square(x):
    return isqrt(x.numerator)**2 == x.numerator and isqrt(x.denominator)**2 == x.denominator


def step(q, m):
    return 3*q + 4*m, 2*q + 3*m


for q in range(2, 180):
    for v in range(180):
        a = F(1 + 2*v*v, q*q)
        if a != 1:
            assert q*q * abs(a - 1) >= (1 if a < 1 else 2)

for u in range(1, 150):
    for v in range(150):
        q2 = 1 + 2*(u*u + v*v)
        if isqrt(q2)**2 == q2:
            sin2 = F(u*u, u*u + v*v)
            assert not u % 2 and not v % 2 and q2 >= 1 + 8/sin2
print("PASS bounded axial and tilted searches")

for norm, pair in [(2, (2, 1)), (-1, (1, 1))]:
    for n in range(80):
        pair = step(*pair)
        q, v = pair
        a = F(1 + 2*v*v, q*q)
        assert q*q - 2*v*v == norm and not square(2/a)
        assert q*q * abs(a - 1) == (1 if a < 1 else 2)
x, y = 1, 0
for n in range(80):
    x, y = step(x, y)
    q, u, v = 3*x, 2, 3*y
    sin2 = F(u*u, u*u + v*v)
    assert q*q == 1 + 2*(u*u + v*v) == 1 + 8/sin2
    assert gcd(u, v) == 2 and not square(F(q*q-1, 4))
print("PASS 80 exact equality cases in each of three rows, all with nonsquare coefficient")

# An actual two-mode detuned profile. For a=3/4 the equation is 3q²-8v²=4.
pairs = [(2, 1), (18, 11)]
assert all(3*q*q - 8*v*v == 4 for q, v in pairs)
for r in [F(1, 5), F(2, 3), F(9, 10)]:
    for weights in [(1, 0), (0, 3), (3, 4)]:
        inner = sum(w*w * r**(2*(q-1)) for w, (q, _) in zip(weights, pairs))
        bound = r**2 * sum(w*w for w in weights)
        assert inner <= bound and (inner == bound) == (weights[1] == 0)
print("PASS exact two-mode norm tests, including equality and strict inequality")
