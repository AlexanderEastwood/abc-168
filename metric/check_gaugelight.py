"""Exact checks for metric/gaugelight.md. Python 3.9+, no dependencies."""
from fractions import Fraction as Q
from itertools import product
from random import Random

I = range(4)
s = (-1, 1, 1, 1)


def g(i, j):
    return s[i] if i == j else 0


def norm(v):
    return sum(e*x*x for e, x in zip(s, v))


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(Q, row))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in basis:
                basis[j] = [a / v[j] for a in v]
                break
            v = [a - v[j]*b for a, b in zip(v, basis[j])]
    return len(basis)


def kernel_tests():
    def rows(eigen, weyl, t):
        # W_{ijij} = g_ii g_jj w_ij, with equal complementary w's.
        w = (0,) + weyl
        assert sum(eigen) == sum(w) == 0
        def stress(i, j):
            return g(i, j)*eigen[i]

        def W(i, j, k, l):
            return w[i ^ j]*(g(i, k)*g(j, l) - g(i, l)*g(j, k))

        def D(i, j, k, l):
            return (3*(g(i, l)*stress(j, k) - g(j, l)*stress(i, k))
                    + g(j, k)*stress(i, l) - g(i, k)*stress(j, l))

        for i, j in product(I, repeat=2):
            assert sum(s[k]*W(k, i, k, j) for k in I) == 0
        return [[W(i, j, k, l) - t*D(i, j, k, l) for l in I]
                for i, j, k in product(I, repeat=3)]

    timelike = rows((-3, 1, 1, 1), (0, 0, 0), 1)
    assert rank(timelike) == 3 and all(v[0] == 0 for v in timelike)
    strict = (-6, 1, 2, 3)
    spacelike = rows(strict, (17, -10, -7), 1)
    assert rank(spacelike) == 3 and all(v[1] == 0 for v in spacelike)
    assert rank(spacelike + [[-1, 0, 0, 1]]) == 3
    assert rank(spacelike + [[-1, 1, 0, 0]]) == 4
    assert rank(rows(strict, (17, -10, -7), 2)) == 4
    weak = rows((-1, -1, 1, 1), (4, -2, -2), 1)
    assert rank(weak) == 2 and all(v[:2] == [0, 0] for v in weak)
    assert rank(weak + [[-1, 1, 0, 0], [-1, -1, 0, 0]]) == 4
    print("Algebraic kernel dimensions: 0, 1 timelike, 1 spacelike, 2 weak")
    print("Transverse null directions complete the linear system")


def derivative_tests():
    rng = Random(854)
    def r():
        return rng.randint(-4, 4)

    def symmetric():
        m = [[r() for _ in I] for _ in I]
        return [[m[i][j]+m[j][i] for j in I] for i in I]

    # Arbitrary formal jets in a normal frame. Compare the antisymmetric
    # derivative of the Hessian with the Schouten and matter expansion.
    for _ in range(40):
        P, T = symmetric(), symmetric()
        T[0][0] = sum(T[i][i] for i in (1, 2, 3))
        dP, dT = [symmetric() for i in I], [symmetric() for i in I]
        u, b, lam = Q(1+abs(r())), Q(1+abs(r())), Q(r())
        p = [r() for i in I]
        h = (norm(p)+lam/3)/(2*u)
        H = [[-u*P[i][j]+b*u**3*T[i][j]+h*g(i, j) for j in I] for i in I]

        def times(v):
            return sum(v[j]*p[j]*s[j] for j in I)

        dh = [(times(H[i])-p[i]*h)/u for i in I]

        def dH(i, j, k):
            return (-p[i]*P[j][k]-u*dP[i][j][k]+3*b*u**2*p[i]*T[j][k]
                    + b*u**3*dT[i][j][k]+dh[i]*g(j, k))

        for i, j, k in product(I, repeat=3):
            schouten = (g(i, k)*times(P[j])-g(j, k)*times(P[i])
                        - p[i]*P[j][k]+p[j]*P[i][k])
            D = (3*(p[i]*T[j][k]-p[j]*T[i][k])
                 + g(j, k)*times(T[i])-g(i, k)*times(T[j]))
            curl = (-u*(dP[i][j][k]-dP[j][i][k]) +
                    b*u**3*(dT[i][j][k]-dT[j][i][k]))
            assert dH(i, j, k)-dH(j, i, k) == schouten+b*u**2*D+curl
        # Wronskian comparison on an affinely parametrized null ray.
        v, Pkk, Tkk = Q(1+abs(r())), r(), abs(r())
        ddu, ddv = [-Pkk*x + b*Tkk*x**3 for x in (u, v)]
        w = v/u
        assert u*ddv-v*ddu == b*Tkk*u**4*(w**3-w)
    print("40 exact Hessian curl and null comparison tests passed")


def models():
    # kappa=1 and C=2, so both signs of slope have unit magnitude.
    # T in the flat representative has diagonal (3,1,1,1).
    for eta, sign in product(range(-3, 4), (-1, 1)):
        u = Q(1, 5+sign*eta)
        du, ddu = -sign*u**2, 2*u**3
        h = -du**2/(2*u)
        assert ddu == 3*u**3/2-h and u**3/2+h == 0
        if eta == 0:
            assert u == Q(1, 5)
        else:
            assert u != Q(1, 5-sign*eta)
    # Four launch rays and a transverse segment from the first midpoint.
    events = [(0, 0, 0, 0), (2, 2, 0, 0), (2, -2, 0, 0),
              (2, 0, 2, 0), (2, 0, 0, 2), (2, 1, 1, 0)]
    assert all(norm(x) == 0 for x in events[:5])
    assert norm([x-y for x, y in zip(events[-1], (1, 1, 0, 0))]) == 0
    assert rank([[1, *x, norm(x)] for x in events]) == 6
    for d, x in product((-2, -1, 0, 1, 2), events):
        a, B = 24, (1, -2, 1, 3)
        lam = 12*a*d-3*norm(B)
        u = a+sum(z*y for z, y in zip(B, x))+d*norm(x)
        p = [z+2*d*e*y for z, e, y in zip(B, s, x)]
        assert u > 0 and Q(3*norm(p)+lam, 6*u) == 2*d
    print("Both radiation branches and six independent vacuum rates verified")


if __name__ == "__main__":
    kernel_tests()
    derivative_tests()
    models()
