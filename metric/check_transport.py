"""Transport eigenvalues, cover frequencies and rational coupling checks."""
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


# Signed logarithms in units of log(2), with arbitrary lower triangular entries.
for b, c in [(3, -5), (0, 7), (-2, -2), (6, -6)]:
    for x, y in [(1, 0), (0, 1), (1, 1), (3, -2)]:
        h = b*x + c*y
        for shear in [-7, 0, 2]:
            matrix = ((F(2)**h, 0), (shear, F(2)**(-h)))
            (u, v), (r, s) = matrix
            assert u*s - v*r == 1 and u+s == F(2)**abs(h) + F(2)**(-abs(h))
        cross = ((b+c)**2-b*b-c*c)//2
        assert h*h == b*b*x*x + 2*cross*x*y + c*c*y*y
print("PASS transport spectra and polarization, including opposite and zero logs")


def dual(M, i, j):
    (a, b), (c, d) = M
    det = a*d - b*c
    x, y = F(d*i - c*j, det), F(a*j - b*i, det)
    assert (a*x + c*y, b*x + d*y) == (i, j)
    return x, y


# Sheared sixfold cover, with primitive reciprocal index (1,1).
M = ((2, 1), (0, 3))
x, y = dual(M, 1, 1)
assert (x, y) == (F(1, 2), F(1, 6))
N = x*x + y*y
assert N == F(5, 18)
S, a = N/2, N
for q, m in [(3, 2), (17, 12), (99, 70)]:
    assert a*q*q == 2*(S + N*m*m)
for u, v, d in [(3, 1, 6), (1, 0, 5), (7, -4, 9)]:
    assert gcd(u, v) == 1
    s, t = next((s, t) for s in range(-10, 11) for t in range(-10, 11)
                if u*t - v*s == 1)
    cover = ((d*t, -v), (-d*s, u))
    assert dual(cover, 1, 0) == (F(u, d), F(v, d))
    assert dual(cover, 0, 1) == (s, t)
for u, v, d in [(6, 2, 5), (9, -6, 7), (0, 4, 3)]:
    g = gcd(u, v)
    h = next(j for j in range(1, d) if j*g % d == 1)
    assert g > 1 and all((h*F(w, d) - F(w, g*d)).denominator == 1 for w in (u, v))
for u in range(3):
    for v in range(3):
        assert (not ((u*u + v*v) % 3)) == (u == v == 0)
print("PASS sheared cover, middle sequence and obstruction modulo three")

for p, k, sigma, gamma in [(F(1), 1, F(1, 4), F(1, 4)),
                           (F(5, 3), 2, F(4, 5), F(3, 11))]:
    Lambda = -(k*sigma + k*gamma/(2*p))/p
    S = k*sigma + k*gamma/p
    assert S*S == (k*sigma)**2 - 2*Lambda*k*gamma
    c = S/N
    for q in (100, 1000, 10000):
        # Target a0=2N*(7/5)^2, with a coprime nearby frequency.
        m = 7*q//5 + 1
        a = 2*N*(m*m+c)/(q*q)
        z = 2*N/a
        assert isqrt(z.numerator)**2 != z.numerator or isqrt(z.denominator)**2 != z.denominator
        assert a*q*q == 2*(S + N*m*m)
        assert abs(a-2*N*F(7, 5)**2) < F(5, q)
print("PASS coupling elimination and nearby nonsquare resonances")

for e in range(1, 25):
    for q in range(2, 150):
        m = isqrt(e*e*(q*q-1)//2)
        if 2*m*m == e*e*(q*q-1):
            assert m % e == 0 and q*q - 2*(m//e)**2 == 1
print("PASS absence of extra frequencies in tested further covers")
