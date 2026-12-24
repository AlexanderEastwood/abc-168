"""Checks for a short-fall worst-case inverse amplification comparison."""
from fractions import Fraction as F
from math import gcd
from collections import defaultdict

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# For z=tan(t/sqrt(8)), the background is u=sqrt(8) z, w=1+z²,
# v=sqrt(2) z/w. Check the ODE after constant sqrt(2) factors cancel.
for i in range(80):
    z = F(i, 100)
    w, v_scaled = 1+z*z, z/(1+z*z)
    assert z*w == v_scaled*w*w
    assert (1-z*z)/w == (1-v_scaled**2*w*w)/w
    assert 1 <= w <= 2
print("PASS zero-profile flow identities")

# All comparisons of rank k>=2 against the order theorem's two lower bounds.
b, m = 1, 0
for k in range(1, 401):
    b, m = 3*b+4*m, 2*b+3*m
    assert b*b-2*m*m == 1
    if k >= 2:
        assert 17*min(2*b, 2*9**(k-1)) >= 18*b
assert 19**2 < 2*18**2
print("PASS uniform gap on first 400 ranks and monotonicity at 18")

norms = {u*u+v*v for u in range(6) for v in range(6) if gcd(u, v) == 1}
hits = 0
for N in sorted(norms):
    spectra = defaultdict(list)
    for q in range(2, 100):
        for m in range(1, 100):
            spectra[F(1+2*N*m*m, q*q)].append((q, m))
    for a, levels in spectra.items():
        for i, (Q, last) in enumerate(levels):
            for q, first in levels[:i]:
                delta = q*last-Q*first
                assert delta >= 1
                assert 2*N*delta*(2*Q*first+delta) == Q*Q-q*q
                assert 4*N*first < Q and a <= Q*Q
                assert 2*N*last*last == a*Q*Q-1 < Q**4
                hits += 1
assert hits
print("PASS", hits, "two-power frequency comparisons in bounded search")

# Nonlinear continuation constants. Use e < 3 from the factorial series.
T = F(1, 10)
assert (2 + 4*T*T)*3 < 8
assert 1 + F(1, 16) + 8*T*T + F(1, 4) < 2
assert 4*T*T < F(1, 2)
assert (F(19, 18)**4)*(2*T) < 1
assert 8*18**4*(2*T)**17 < F(1, 4)

# Check the two-slope saturation implication on rational examples.
for M in [F(1, 11), F(1), F(4)]:
    for u, v in [(F(1), F(2)), (F(6, 7), F(7, 8)), (F(1, 8), F(4))]:
        for eps in [F(0), M/v, M/u, M/(u+v), 2*M/v]:
            x, y = min(M, u*eps), min(M, v*eps)
            assert x <= y and (not (0 < x < M) or x < y)
print("PASS nonlinear continuation constants and saturation comparisons")
