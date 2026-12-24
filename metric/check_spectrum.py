"""Exhaustive integer cutoff for three powers and checks of the inverse theorem."""
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

assert gcd(35, 1224) == 1
limit = 7533
total = integral = 0
regular, other = [], []
for x in range(1, (35*limit-1)//34 + 1):
    for y in range(17*x//3 + 1, isqrt(289*x*x + 35*limit)//3 + 1):
        total += 1
        t, rem = divmod(y*y - x*x, 35)
        if rem:
            continue
        integral += 1
        b = 9*t - 8*x*x
        assert 1 <= b <= limit and 9*y*y - 289*x*x == 35*b
        z2 = x*x + 1224*t
        z = isqrt(z2)
        if z*z != z2:
            continue
        for q, m in [(3, x), (17, y), (99, z)]:
            assert 8*m*m == t*q*q - b
        if y == 6*x:
            assert t == b == x*x and z == 35*x
            regular.append(x)
        else:
            other.append((x, y, z, t, b))
assert (total, integral) == (16248, 1162)
assert regular == list(range(1, 87))
assert other == [(3, 172, 1017, 845, 7533)]
assert 845*577**2 - 7533 == 8*35164684
assert 5929**2 < 35164684 < 5930**2
print("PASS", total, "pairs,", integral, "integral t,", len(regular), "regular triples")
print("Only exception (x, y, z, t, b)", other[0], "fails the next power")

for r in (1, 2, 3, 7, 86):
    X, h = 1, 0
    for _ in range(100):
        Y, k = 3*X + 8*h, X + 3*h
        assert X*X + Y*Y - 6*X*Y == -8 and gcd(h, k) == 1
        assert 8*(r*k)**2 == r*r*(Y*Y - 1)
        X, h = Y, k

# Check the polynomial identity without division, including nonzero defects.
for X, Y in [(3, 17), (17, 99), (99, 577)]:
    for x in range(1, 18):
        for y in range(6*x, 10*x):
            A = F(y*y-x*x, Y*Y-X*X)
            B = A*X*X - x*x
            L = x*x + y*y - 6*x*y
            assert A > 0 and B > 0 and A*Y*Y-B == y*y
            assert (L - 16*B + 8*A) * (A*X*Y - 3*B + x*y) == 48*B*(B-A)
print("PASS rescalings, neighboring coprimality and exact defect identity")
