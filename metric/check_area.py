"""Compare actual two-angle spin transports with the signed area formula."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import cos, pi, sin
from pathlib import Path

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

spec = spec_from_file_location("wilson", Path(__file__).with_name("check_wilson.py"))
W = module_from_spec(spec)
spec.loader.exec_module(W)


def detour(length, r):
    a = .1*length**r
    theta, w = .84, 1.9
    # A closed, zero-mean circuit, piecewise smooth across the joins.
    def curve(y):
        t = 2*pi*y
        return sin(t), cos(t)-cos(2*t), 2*pi*(-sin(t)+2*sin(2*t))

    def gen(y, active):
        x, z, dz = curve(y)
        ang = theta + a*x*active
        alpha = -.45 - sin(length*y)
        return (0, length*alpha-a*active*cos(ang)*dz, length*w*sin(ang), 0)

    n = 640
    A, B = [W.transport(lambda y: gen(y, state), 0., 1., n) for state in (0,1)]
    G = W.mul(W.inv(A), B)
    integral = 0.
    for i in range(n):
        x, z, dz = curve(i/n)
        integral += cos(theta+a*x)*dz/n
    beta = -.5*a*integral
    assert abs(beta/a**2+pi*sin(theta)/2) < .01
    ideal = (cos(beta), sin(beta), 0., 0.)
    return W.norm(W.sub(G, ideal))/(length*a*a)


for r in (0, .125, .25, .45):
    ratios = [detour(2**(-i),r) for i in (4, 6, 8, 10)]
    assert max(ratios) < 15, ratios
print("PASS 16 angular-loop phases and remainder bounds in a moving spin frame")

trials = 0
for j in range(50):
    r = F(j, 100)
    xi = 4*r/(1+2*r)
    assert xi == 2*r+(1-2*r)*2*r/(1+2*r)
    assert 1-xi/2 == 1/(1+2*r)
    for s in (F(1,8), F(1,2), F(1), F(2), F(4)):
        d = min(2*s+3, (1+2*r)*(s+2))
        terms = (F(1,2)-(s+F(3,2))/d, 1-xi/2-(s+2)/d)
        assert max(terms) == 0
        assert (d < 2*s+3) == (r < (s+1)/(2*s+4))
        trials += 1
print("PASS", trials, "interpolation, two-regime balance and transition tests")
