"""Exact differential identities and amplitude dilation for curve.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use Python without -O.")

count = 0
for i in range(101,123):
    c = F(i,100)
    z = F(3,2)-c*c
    assert 0 < z < F(1,2)
    mu = c*(1-z)/z
    Dmu = -c/z**2-(1-z)/(2*c*z)
    prim = 1/(c*(1-z))
    g = z*prim
    assert g*mu == 1 and prim <= 2 and 0 < -Dmu*g*g <= 5
    for variance in (0,1,100,10**6):
        dzdy = variance/Dmu
        dxdy = dzdy/z-mu
        assert dxdy < 0 and prim*dzdy-g*dxdy == 1
        count += 1
print("Radius differential and inverse identities:",count)
for n in range(1,10):
    s = F(n,10)
    for scale in (2,3,5):
        weights = [3,17,99]
        for d in (0,1,2):
            assert sum(q**d*(scale*s)**q for q in weights) == sum(
                q**d*scale**q*s**q for q in weights)
print("Dilation verified through the second moment at 27 test points")
