"""Exact inequalities for the two-mode winding proof in degenerate.md."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with checks enabled.")


def a(digits):
    """Digits following the decimal point."""
    return F("0."+digits)


def exp_sum(x, n):
    return sum(x**j / factorial(j) for j in range(n+1))


k1, k2 = F("2.828"), F("16.97")   # lower bounds
d1, d2 = 3/k1, 17/k2               # upper bounds
assert k1**2 < 8 and k2**2 < 288 and 288 == 6**2*8
assert F("2.829")**2 > 8 and d1 > d2
half3 = F(3, 2)
assert half3+(half3/k1)**2/4+half3 < F("1.76")**2
assert d1*half3/k1/2 + F("1.76") < F("2.1")
assert F(1,99)+d1*half3/k1/2 < a("31")
assert (99-a("31"))/(99+F("2.1")) > a("975")
print("Mode perturbation bounds verified for weights 3, 17 and all weights >= 99")

R, b = F(10,3), F(7,3)
ratio = F("5.82")
assert b == R-1 and F(577,99) > ratio and 6-1/ratio > ratio
t = a("61")
assert exp_sum(-t, 7) > a("543")  # odd Taylor truncation
assert exp_sum(t*ratio, 12) * a("029") > 1
# The ratio of successive summands decreases. From index 2 on it is
# below 1/2, bounding the tail by twice its first term.
assert exp_sum(t*ratio**2*(ratio-1), 2) > 2*R
assert exp_sum(t*ratio**2, 10)*a("0001") > 2*R**2
assert a("975")*a("543") > 1/b + a("029")*R + a("0001")
print("Geometric dominance for a high mode verified")

C = F("10.56")
assert a("34")**17 * 10**3 < a("511")**17
assert a("34")**17 * 25**3 < a("601")**17
assert F("1.76")+F("5.1")*a("601")+F("19.1")*a("30") < C
assert a("601")+a("30")+C*b/(99*(1-R/ratio)) < F("1.49")
for f, target in [(10,a("001")), (F(5,2),a("122"))]:
    # The first exponent difference (99/17)*(ratio-1) exceeds 20.
    assert F(99,17)*(ratio-1) > 20
    h = R/F(f)**20
    assert h < 1 and (C*b/((1-h)*target))**17 < F(f)**99
print("Enlarged cuts and the two outer-arc tail bounds verified")

# At all tested radii the diagonal mismatch at q=3 decreases in r.
# Use an upper bound on k_1 to lower bound d_1 in the subtraction.
assert 3-k1-a("92")*(3/F("2.829")-1) < a("12")
assert 17-k2 <= a("03")
p, v, tail = a("34"), a("012"), a("001")
Q = a("123")
assert p/k1+v/k2+tail/(99*98) < Q
s = p+v+tail/99
assert half3-s > F("1.06")**2
assert half3+s+Q**2/4 < F("1.37")**2
assert d1*Q/2 < a("066") and 17+F("1.37")+d2*Q/2 < F("18.44")
assert p*(a("12")+a("066"))+v*F("18.44")+tail < a("286")
assert half3-p*a("9")+v+tail+Q**2/4 < F("1.102")**2
assert 3*p-(1-p)*F("1.102") > a("29")
assert a("2")*F("1.06")*p*F("4.06") > a("25")
print("First-mode circle error and separation verified")

p, v, tail = a("511"), a("12"), a("122")
Q = a("19")
assert p/k1+v/k2+tail/(99*98) < Q
s = p+v+tail/99
low, high = a("92"), F("1.47")
assert s < a("64")
assert half3-s > low**2 and half3+s+Q**2/4 < high**2
assert d1*Q/2 < a("101")
assert a("12")+a("101") < a("23") and a("03")+a("101") < a("14")
# pi < 22/7 follows by integrating x^4(1-x)^4/(1+x^2) on [0,1].
# sin(0.5)>0.45 proves arcsin(0.45)<0.5.
def sin_lower(x):
    return x-x**3/6


assert sin_lower(a("5")) > a("45")
assert 6*a("7") > F(22,7)+1
assert 3*sin_lower(a("1")) > a("23")
assert 17*a("45") > a("14")+tail/v
t = a("8")
assert 1-t**2/2+t**4/24-t**6/720 > a("69")
for r in (low, high):
    for w in (F(0), p*(3+r)):
        assert r**2+w**2-2*r*w*a("69") < F("1.66")**2
assert F("1.66")+a("23")*p+a("14")*v+tail < 17*v
print("Second-mode sector signs and arc separation verified")
