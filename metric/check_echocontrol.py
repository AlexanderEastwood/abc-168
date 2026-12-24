"""Rational leading coefficient tests for the complete wave control."""
from fractions import Fraction as Q
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng = Random(98)
def pos():
    return Q(rng.randint(1,89),rng.randint(1,127))

for _ in range(256):
    r,L,I,J=pos(),pos(),pos(),pos()
    beta=J*L*L/(8*I*(1+1/r)**3)
    q=-3*beta*I/r
    assert r*q==-3*beta*I
    shift=-q/r
    e2=beta*I/L
    gain=r*r
    angle2=4*e2*(1+1/r)**2
    assert 8*e2*(1+1/r)**3/L==J
    assert (1+r)**2*shift/(L*angle2)==Q(3,4)
    assert gain*(2*shift-shift)/(2*e2*L)==Q(3,2)
    # Affine boost pulls back the metric and the central worldline.
    e,du,dv,H=pos(),pos(),pos(),pos()
    assert H/e**2*(e*du)**2-2*(e*du)*(dv/e)==H*du**2-2*du*dv
    assert (e**2*du/2)/e==e*du/2
print("Pulse coefficients, both time ratios and boost pullback: 256 rational trials")
