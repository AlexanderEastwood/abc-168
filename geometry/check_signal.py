"""Two symmetric arms. Rational coefficients and an independent quadrature."""
from fractions import Fraction as F
from math import cos, cosh, exp, log, pi, sin, sinh

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def exact():
    # ln(2) is used for both the offset and peak excursion.
    # r(T)-r(0) = (2/3)*pi*ln(2); divide the loop integral by pi.
    u = F(2)
    ch, sh = (u+1/u)/2, (u-1/u)/2
    assert (ch, sh) == (F(5, 4), F(3, 4))
    area = -F(4, 3)*F(2, 3)*sh*(ch-1)
    phase = (-3*area, 2*area)
    assert phase == (F(1, 2), F(-1, 3))
    assert 2*phase[0]+3*phase[1] == 0
    print('Relative phases in units of pi:', *phase)
    # Gauss-law residual divided by iD c a b^2 at x=0.
    residual = F(2, 3)*ch
    assert residual == F(5, 6)
    print('Normalized vacuum residual at the start:', residual)


def simulate():
    # Pick v=1/2 and T=1. Evaluate the two connections independently.
    T, v, s0 = 1., .5, log(2)
    a, b = 2*pi*s0/(3*T), 2*s0/(v*T)
    n = 16384
    def f(x):
        s = s0+b*x
        return -(exp(s)+exp(-s))/3
    def integral(side):
        total = 0.
        for k in range(n):
            t = T*(k+.5)/n
            total += f(side*v*min(t,T-t))
        return a*T*total/n
    delta = integral(1)-integral(-1)
    assert abs(delta+pi/6) < 1e-8
    for c in (0, 1, -1):
        t2, t3 = -3*c*delta, 2*c*delta
        for theta in (t2, t3):
            assert abs(cos(theta)**2+sin(theta)**2-1) < 1e-12
        probs = [(1+cos(t))/2 for t in (t2,t3)]
        target = [1.,1.] if not c else [.5,.75]
        assert max(abs(x-y) for x,y in zip(probs,target)) < 1e-8
        off = (1+cos(pi/2+t2))/2
        assert abs(off-(1-c)/2)<1e-8
        print('Coefficient', c, 'zero-offset probabilities', *[f'{p:.6f}' for p in probs])
    for x in [-v*T/4, 0., v*T/4]:
        dx = 1e-4
        electric = lambda y: 2*a*b*sinh(s0+b*y)/3
        observed = (electric(x+dx)-electric(x-dx))/(2*dx)
        expected = 2*a*b*b*cosh(s0+b*x)/3
        assert abs(observed/expected-1)<1e-7
    print('PASS')


if __name__ == '__main__':
    exact()
    simulate()
