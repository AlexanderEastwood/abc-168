"""Rotation covariance, marked axis readout and angular null return checks."""
from fractions import Fraction as F
from math import acosh, cosh, exp, isclose, log, pi, sqrt


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def times(p, q):
    x, y = p
    a, b = q
    return x*a-y*b, x*b+y*a


def star(p):
    return p[0], -p[1]


def axis(p):
    return times(star(p), star(p))


def read(p):
    x, y = p
    return x*x/(x*x+y*y)


directions = [(F(i, 5), F(j, 5)) for i in range(-5, 6)
              for j in range(-5, 6) if i*i+j*j == 25]
assert len(directions) == 12
tests = 0
for theta in directions:
    for phi in directions:
        for alpha in directions:
            rotated = times(theta, alpha)
            assert axis(rotated) == times(axis(theta), axis(alpha))
            assert times(rotated, star(times(phi, alpha))) == times(theta, star(phi))
            assert read(axis(theta)) == read(star(axis(theta)))
            # A diagonal offset rotates the observed trace-free line by 90 degrees.
            diagonal = times(axis(phi), (0, -1))
            assert 1-read(diagonal) == read(axis(phi))
            tests += 1
print("Rotation and axis checks:", tests)
for M in (2, 3, 4):
    for D in (1, 5, 7, 13):
        points = [(i*i+M*M*j*j, i, j) for i in range(-5, 6)
                  for j in range(-5, 6) if i or j]
        assert sorted(points)[:2] == [(1, -1, 0), (1, 1, 0)]
        ksigma, ah, initial = 0.71, 1.3, 1.75
        length = sqrt(2)*pi*D
        final = ah*cosh(acosh(initial/ah)+length*sqrt(ksigma))
        # Independent quadrature in log radius.
        count = 20000
        step = log(final/initial)/count
        integral = sum(step/sqrt(ksigma*(1-(ah/initial)**2*exp(-2*step*(i+0.5))))
                       for i in range(count))
        assert isclose(integral, length, rel_tol=1e-6)
print("Angular null travel cases:", 12)
print("PASS")
