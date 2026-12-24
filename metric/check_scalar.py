"""Algebraic checks for the intrinsic scalar readout. No evolution is simulated."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def scale(c, A):
    return [[c*x for x in row] for row in A]


def transpose(A):
    return list(zip(*A))


def add(A, B):
    return [[x+y for x, y in zip(u, v)] for u, v in zip(A, B)]


def multiply(*args):
    A = args[0]
    for B in args[1:]:
        A = [[sum(x*y for x, y in zip(u, v)) for v in zip(*B)] for u in A]
    return A


def determinant(A):
    return A[0][0]*A[1][1] - A[0][1]*A[1][0]


def trace(A):
    return A[0][0]+A[1][1]


def tf(A):
    return add(A, scale(-trace(A)*F(1, 2), I))


def inverse(A):
    return scale(F(1)/determinant(A), [[A[1][1], -A[0][1]], [-A[1][0], A[0][0]]])


def congruence(A, B):
    return multiply(transpose(B), A, B)


def sqrt_exact(x):
    a = F(isqrt(x.numerator), isqrt(x.denominator))
    assert a*a == x
    return a


I = [[1, 0], [0, 1]]
D = [[1, 0], [0, -1]]


def spectrum(m, k):
    t = sum(m)
    common = (t*t - sum(x*x for x in m))/4
    return [((1+t)*x-x*x-common)/k for x in m]


def root_terms(lam, k):
    d = 1+k*sum(lam)
    return [(d-sqrt_exact(d*d-4*k*(x-lam[1])))/2 for x in lam]


pairs = 0
for u, k in product((F(1, 9), F(3, 4), F(7, 2)), (F(2, 3), F(11, 6))):
    base = [F(0), F(0), u, u]
    lam = spectrum(base, k)
    assert -8*lam[1]/sum(lam)**2 == k
    assert root_terms(lam, k) == base
    derivative = sum(k*(x-lam[1]-m*sum(lam))/(1+k*sum(lam)-2*m)
                     for x, m in zip(lam, base)) - k*sum(lam)
    assert derivative == -2*u*u
    for i in range(1, 13):
        e = F(i, 256)
        m = [-e**4, F(0), u-e, u+e]
        lam = spectrum(m, k)
        assert lam == sorted(lam)
        assert root_terms(lam, k) == m
        assert sum(m) == k*sum(lam)
        for j in range(3):
            rest = set(range(4)) - {j, j+1}
            assert k*(lam[j+1]-lam[j]) == (m[j+1]-m[j])*(1+sum(m[l] for l in rest))
        pairs += 1
print("Exact Ricci inversion tests:", pairs)

readings = 0
for i, chi, w, basis in product(range(-8, 9), (F(5, 12), F(3, 7), F(7, 13)),
                                (F(-2, 7), F(3, 8)),
                                (I, [[2, -1], [3, 1]], [[1, 2], [2, 1]])):
    t = F(i, 9)
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    D_theta = congruence(D, [[c, -s], [s, c]])
    ell2 = F(7, 3)
    # chi denotes the tangent of the latitude, w denotes T applied to latitude.
    z, dz = (1-chi*chi)/(1+chi*chi), -4*chi*w/(1+chi*chi)
    P = congruence(scale(ell2, add(I, scale(z, D_theta))), basis)
    A = congruence(scale(ell2*dz, D_theta), basis)
    G = [[F(1, 8), F(1, 3)], [F(-2, 5), F(1, 7)]]
    # G is the angular block of the Levi-Civita connection along T.
    # Projecting grad_i T gives G i, so the Lie derivative restores both terms.
    cov = add(A, scale(-1, add(multiply(transpose(G), P), multiply(P, G))))
    assert add(cov, add(multiply(transpose(G), P), multiply(P, G))) == A
    J = multiply(inverse(P), A)
    assert -4*ell2*w*w/determinant(J) == ell2
    C = add(P, scale(-trace(inverse(J))/2, A))
    assert C == congruence(scale(ell2, I), basis)
    L = tf(inverse(J))
    for shift in (F(0), F(1, 10**4), F(-1, 5)):
        h = congruence([[5, shift], [shift, 3]], basis)
        S = tf(multiply(inverse(C), h))
        U = trace(multiply(S, L))**2 / (trace(multiply(S, S))*trace(multiply(L, L)))
        assert U == (c*c-s*s-2*shift*c*s)**2/(1+shift*shift)
        assert abs(U-(c*c-s*s)**2) <= 2*abs(shift)
        readings += 1
print("Reference recovery and angle tests in changed bases:", readings)
print("PASS")
