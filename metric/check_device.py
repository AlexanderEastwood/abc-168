"""Finite checks for device.md. Exact cyclic algebra and numerical examples."""
from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import pi, sin, sqrt

if not __debug__:
    raise SystemExit("Checks require assertions.")


def rank(matrix):
    rows = [list(map(F, row)) for row in matrix]
    k = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(k, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[k], rows[i] = rows[i], rows[k]
        for a in rows[k+1:]:
            c = a[j] / rows[k][j]
            for b in range(j, len(a)):
                a[b] -= c*rows[k][b]
        k += 1
    return k


def exact(L):
    # Symplectic form in coordinates (Q,y,p,pi). Unit pulse.
    A = ((1,0,0,0), (0,1,0,0), (0,1,1,0), (1,0,0,1))
    J = ((0,0,1,0), (0,0,0,1), (-1,0,0,0), (0,-1,0,0))
    for i, j in product(range(4), repeat=2):
        assert sum(A[k][i]*J[k][l]*A[l][j] for k, l in
                   product(range(4), repeat=2)) == J[i][j]
    # Maintain chi^j as a cyclic exponent. A monomial survives iff
    # its charge vanishes. Unequal exponents first occur at degree L.
    first = [(a,b) for a,b in product(range(L+1), repeat=2)
             if a+b <= L and a != b and (2*(a-b)) % L == 0]
    assert first == [(0,L), (L,0)]
    q, m, powers = 1, 0, []
    for i in range(1, 22):
        q, m = 3*q+4*m, 2*q+3*m
        assert m % L in (0, 2, L-2)
        if i <= 4:
            powers.append(q-2)
    for n in range(1, 5):
        assert rank([[t**p for p in powers[:n]] for t in range(1,n+1)]) == n
    for den in (2, 7, 10):
        e = F(1,den)**L
        assert e / F(1,den)**(L-1) == F(1,den)
    print("L =", L, "first phase terms", first, "four sample ranks and threshold OK")


def oscillator(L):
    chi = exp(4j*pi/L)
    nu = sqrt(4 + 4*sin(2*pi/L)**2)
    dt = 0.015
    angle = exp(1j*nu*dt)

    def fourier(v):
        return sum(x*chi**(-r) for r, x in enumerate(v))/L

    def lap(v):
        return [2*x-v[r-1]-v[(r+1)%L] for r, x in enumerate(v)]

    for offset in range(L):
        xi = 0.7*chi**offset
        p = [2*(xi*chi**r).real for r in range(L)]
        assert abs(fourier(p)-xi) < 1e-12
        assert abs(4*xi + fourier(lap(p))-nu**2*xi) < 1e-12
        c, X = xi, []
        for i in range(4):
            y = [((r+offset)%L + 2*i)**2 / 11 for r in range(L)]
            X.append(fourier(y))
            c = angle*c + X[-1]
        for x in X:
            corrected = c.conjugate()*x
            for j, y in enumerate(X):
                corrected -= angle**(j-3)*x*y.conjugate()
            assert abs(angle**4*corrected-xi.conjugate()*x) < 1e-11
    print("Numerical oscillator checks for", L, "joint shifts OK")


def distortion(L):
    count = 0
    for r, s, u, j in product((0,0.25,1,2), (0,1,2), range(11), range(51)):
        z = (u/10)*exp(1j*pi*j/(50*L))
        d2 = r*r+s*s-2*r*s*z.real
        out2 = r*r+s*s-2*r*s*(z**L).real
        assert d2-1e-12 <= out2 <= L**2*d2+1e-12
        count += 1
    print("Normalized tensor squared-distance comparisons:", count)


for length in (3, 5, 7):
    exact(length)
    oscillator(length)
    distortion(length)
