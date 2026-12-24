"""Rational gap, variance and noise checks for curvepure.md."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Checks require assertions.")

weights = [3,17]
for _ in range(99):
    weights.append(6*weights[-1]-weights[-2])
for a,b in zip(weights,weights[1:]):
    assert 3*b >= 17*a
    assert b*b > F(3,2)*(10+a+F(3,8))**2
for q in weights:
    assert 6*(1+F(9,2)*(q+3))**2 <= (25*q)**2
    for j in weights:
        gap = (5*j-q)*(j-5*q)
        assert gap == -16*q*q if j == q else gap >= 0
print("Pure gaps exceed 10 and labels meet the spacing test:",len(weights))

# Rational fixtures with m=c(1-z)/z. Construct a mixture whose
# mean is m by splitting between one lower and one higher label.
count = 0
for c in (F(i,100) for i in range(112,123)):
    z = F(3,2)-c*c
    m = c*(1-z)/z
    beta = 1/(1+z/(1-z)+z/(2*c*c))
    assert 0 < beta < 1
    for a,b in product(weights[:3],weights[:6]):
        if not a < m < b:
            continue
        p = [(b-m)/(b-a),(m-a)/(b-a)]
        labels = [a,b]
        w = [q*r/m for q,r in zip(labels,p)]
        assert sum(w)==1
        L = sum(q*r for q,r in zip(labels,w))
        variance = sum((q-m)**2*r for q,r in zip(labels,p))
        assert variance == m*(L-m)
        assert m <= m+beta*(L-m) <= L
        second = sum(q*q*r for q,r in zip(labels,p))
        E = (z*second+c*m*z+(z*z-2*z)/2)/(c*c)
        assert E == (1-z)*L/c+1-z+(z*z-2*z)/(2*c*c)
        count += 1
print("Two-channel identities on rational fixtures:", count)
width = F(25,250)
lower = (1-width-F(1,5))*(5-1-width)-F(16,5)*F(7,10)
assert lower == F(49,100)
assert lower/(1+width)/2 > 2*width
print("At discrepancy 1/250, the forced drop for share <= 7/10 exceeds band width")
assert F(7,10)*(1-F(2,49)) > F(2,3)
assert F(24,250**2) < F(2,100)**2
assert F(11,10)*F(4,100)/(F(64,100)*F(2,3)) < F(104,1000)
assert 1/(1+F(52,1000)) > F(95,100)
print("Derivative share > 2/3 throughout, profile share > 95 percent somewhere")
