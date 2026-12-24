"""Exact algebraic tests of the wavefront calculation on homogeneous data."""
from fractions import Fraction as F
from itertools import product


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def scale(c, A):
    return [[c*x for x in row] for row in A]


def add(*args):
    return [[sum(xs) for xs in zip(*rows)] for rows in zip(*args)]


def mul(*args):
    A = args[0]
    for B in args[1:]:
        A = [[sum(x*y for x, y in zip(u, v)) for v in zip(*B)] for u in A]
    return A


def tr(A):
    return A[0][0]+A[1][1]


def tf(A):
    return add(A, scale(-tr(A)*F(1, 2), I))


def rotation(t):
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    return [[c, -s], [s, c]]


def rotate(A, O):
    return mul(list(zip(*O)), A, O)


def ricci_terms(inverse, hu, hv):
    return scale(F(1, 4), add(scale(-tr(mul(inverse, hu)), hv),
                              scale(-tr(mul(inverse, hv)), hu),
                              scale(2, mul(hu, inverse, hv)),
                              scale(2, mul(hv, inverse, hu))))


I = [[1, 0], [0, 1]]
D = [[1, 0], [0, -1]]
trials = 0
angles = 0
for a, da, a0 in product([F(4, 3), F(9, 5), F(7, 2)], [F(1, 9), F(5, 4)], [F(1), F(6, 5)]):
    inverse = scale(1/a**2, I)
    hu = scale(2*a*da, I)
    hv = scale(2*a*da, I)
    amp = a*a0
    kappa, sigma, gamma = F(4, 3), F(5, 6), F(7, 11)
    R = 2*kappa*sigma/a**2
    Rdot = -4*kappa*sigma*da/a**3
    assert -Rdot/(2*R) == da/a
    for j in range(-4, 5):
        shear = scale(amp, rotate(D, rotation(F(j, 7))))
        diff = add(ricci_terms(inverse, hu, add(hv, shear)),
                   scale(-1, ricci_terms(inverse, hu, hv)))
        assert diff == scale(da/a, shear)
        assert tr(diff) == 0
        trials += 1
    for j, pulse in product(range(-11, 12), [F(1, 10), F(-3, 17)]):
        O = rotation(F(j, 13))
        t = F(j, 13)
        cos2 = tr(mul(D, rotate(D, O)))*F(1, 2)
        # The first variation of inverse h at a^2 I in direction amp D.
        inv_derivative = scale(-amp/a**4, D)
        rotated = mul(O, inv_derivative, list(zip(*O)))
        potential = sigma*(rotated[1][1]-rotated[0][0])
        assert potential == 2*sigma*amp*cos2/a**4
        for frame in (rotation(F(3, 5)), mul(D, rotation(F(8, 17)))):
            h = add(scale(a*a, I), scale(amp*pulse, D))
            P = add(I, scale(pulse*abs(pulse)*cos2, rotate(D, O)))
            S = tf(scale(1/a0**2, rotate(h, frame)))
            L = tf(scale(gamma/(a0**2*sigma), rotate(P, frame)))
            U = tr(mul(S, L))**2 / (tr(mul(S, S))*tr(mul(L, L)))
            assert U == cos2**2
            angles += 1
print("Trace-free null transport tests:", trials)
print("Jacobi-frame angle tests:", angles)
print("PASS")
