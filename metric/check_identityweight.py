"""Rational certificates for optimal reversal of an amplitude damping example."""
from fractions import Fraction as F


def certify():
    t, r = F(35, 64), F(4, 5)
    a, b = F(9, 25), F(16, 25)
    weight, curvature = F(319, 625), F(63, 400)
    assert a + b == 1 and 0 < a < 1 and 0 < r < 1 and 0 < t < 1
    # Choi domination after recovery.
    p, q = r*r - weight, t*t + (1-r*r)*(1-t*t) - weight
    assert p > 0 and q > 0 and p*q == (r*t-weight)**2
    # Match all coefficients of the arbitrary-recovery pass bound.
    assert a*a - b*b*(1-t*t) == -curvature
    assert a*b*t == curvature*r
    assert b*b == weight - curvature*r*r
    print("Reversed damping: exact identity weight", weight)
    print("One device:", 1-weight, "error")
    print("Independent pair:", 1-weight**2, "error")


if __name__ == "__main__":
    certify()
