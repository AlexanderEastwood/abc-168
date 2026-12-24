"""Algebra checks for the area extrapolation and pulse estimates."""
from fractions import Fraction as F
from math import comb, factorial


for r in range(1, 13):
    # Evaluate a polynomial of degree below r at zero using nodes 1,...,r.
    for k in range(r):
        assert sum((-1)**(j-1)*comb(r, j)*j**k for j in range(1, r+1)) == (k == 0)
    # A polynomial analogue of the smooth pulse on [0,1].
    # Differentiate t^3 (1-t)^(r+4)/6 three times.
    p = [F((-1)**j*comb(r+4, j)*comb(j+3, 3)) for j in range(r+5)]
    assert p[0] == 1
    for k in range(3):
        assert sum(x/(j+k+1) for j, x in enumerate(p)) == 0
    for k in range(r+1):
        assert sum(x*comb(j, k) for j, x in enumerate(p)) == 0
print("12 orders, 78 extrapolation identities and 36 pulse moment cancellations")

# Constant S with eigenvalues +/- a, det J=cos(sqrt(a)t)cosh(sqrt(a)t).
for a in range(1, 10):
    coeff = [sum(F((-a)**j*a**(n-j), factorial(2*j)*factorial(2*n-2*j))
                 for j in range(n+1)) for n in range(4)]
    assert coeff == [1, 0, F(-a*a, 6), 0]
print("Nine exact leading beam coefficients")
