"""Checks for a marker responding to integrated angular separation."""

from fractions import Fraction as F
from math import expm1, atan2, tan, sqrt, hypot
from random import Random

count = 0
for i in range(1, 13):
    for j in range(1, 9):
        for k in range(9):
            s, r = F(i, j), F(k, 8)
            a = 2*s+3  # N proportional to h^-a
            power = (a+1+2*r)/2
            assert a >= 1+2*r
            assert power-2-r == s
            assert power-1-2*r >= s
            assert a-2-r >= s
            count += 1
print("PASS", count, "exact phase budget and stencil exponents")

rng = Random(20019)
count = 0
for _ in range(2000):
    D, c = 10**rng.uniform(-10, 0), 10**rng.uniform(-2, 2)
    assert D*D/expm1(2*c*D*D) <= (1+1e-13)/(2*c)
    v = [rng.uniform(-.25, .25) for i in range(3)]
    t = sqrt(1-hypot(*v)**2)
    phases = [atan2(x, t) for x in v]
    est = [1]+[tan(phi) for phi in phases]
    norm = hypot(*est)
    assert max(abs(y/norm-x) for x, y in zip([t]+v, est)) < 1e-13
    assert all(1-hypot(t, x) <= hypot(*v)**2+1e-14 for x in v)
    count += 1
print("PASS", count, "distance attenuation, phase inversion and visibility checks")
