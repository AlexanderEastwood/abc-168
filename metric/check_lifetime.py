"""Rational checks for lifetime.md. No numerical quadrature is needed."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Checks require assertions.")

count = 0
for q, j, z, c in product((3, 17, 99, 577), (F(1, 7), F(1, 2), F(1)),
                          (F(1, 4), F(1), F(4, 3)), (F(-1, 2), F(4, 5), F(6, 5))):
    delta = z-j
    D = 2*delta-z**2+2*(1-c**2)
    dj = q*j*(1-z)
    dz = q*j-c*delta
    ddelta = q*j*z-c*delta
    dc = 1-c**2+(delta-j*z)/2
    assert ddelta == dz-dj
    assert 2*dc == D+delta*(z-1)
    assert 2*ddelta-2*z*dz-4*c*dc == -2*c*D
    assert 2*dc+(1-z)-dj/q == D+(1-z)**2
    # Integral sign identity. For a null launch D=0. The other terms
    # on the right are logarithmic derivatives after weighting by p.
    lhs = (4*c+2)*(c-1)-delta*(1-2*c/q)
    assert lhs == -2*(dc-c*(c-1)) + (dj-c*j)/q - (dz-c*z)/q
    count += 1
print("Signed clock, constraint and weighted identity:", count, "algebraic jets")

assert F(49, 10)**2 > 16*F(3, 2)
assert F(3, 4)/3 > F(9, 40)
for q in (3, 17, 99, 577):
    delta0 = F(q,2*q+1)
    c0 = (delta0-1)/(4*q+4)
    assert c0 == -F(1, 4*(2*q+1)) and c0+delta0/4 > 0
    assert max(F(1,q), F(q, 2*q-1), F(5, 2*(2*q-2))) < 4
    assert F(1, 2*(2*q-2)) < 1
    # Barrier derivative at z=0,3/2. The lower bound is affine in z.
    assert all(2*(z-1)+q*(2-z)-1 > 0 for z in (F(0), F(3, 2)))
print("Incoming coefficients, contraction margins and barrier inequalities passed")

for h, r in product((F(0), F(1,3), F(7,8)), (F(1,4), F(3), F(15))):
    a = 8*h*h
    p = r/(r*r+a)
    c = (r*r-a)/(r*r+a)
    assert (8*h*p)**2 == 2*(1-c*c)
    assert p-2*r*p*p == -c*p
    assert 4*a*p*p == 1-c*c
    for t in (r/3,r/2,r):
        K = p*(t*t+a)/t
        assert 0 < K <= r/t
        assert 0 <= 2*a/(t*t+a)-2*a/(r*r+a) <= 2
print("Wave-free solution, kernel and logarithmic derivative identities passed")
