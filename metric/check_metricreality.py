"""Local identities in metricreality.md. Standard library, Python 3.9+."""
from fractions import Fraction as Q
from itertools import product
from typing import NamedTuple


class Gaussian(NamedTuple):
    real: int
    imag: int

    def __add__(self, b):
        return Gaussian(self.real + b.real, self.imag + b.imag)

    def __sub__(self, b):
        return Gaussian(self.real - b.real, self.imag - b.imag)

    def __mul__(self, b):
        r, i = self
        u, v = b
        return Gaussian(r*u-i*v, r*v+i*u)


ZERO = Gaussian(0, 0)
ONE = Gaussian(1, 0)
I = Gaussian(0, 1)
AXES = range(3)


def contraction(c):
    # Coefficients of det(psi) Phi(2I+psi^{-1}).
    a, b, d, e = c, 2*c - 1, 4*c - 3, 8*c - 6
    discriminant = (b*d-a*e)**2 - 4*(b*b-a*d)*(d*d-b*e)
    assert discriminant == 4*c-3
    t = -Q(1, 2)
    assert a + 3*b*t + 3*d*t*t + e*t**3 == 0
    gradient = b + 2*d*t + e*t*t
    assert gradient == Q(1, 2)
    metric = gradient / gradient**3
    assert metric == 4
    # Divide by 4 in the source, two inverse derivative factors
    # of -1/4 and the factor 2 from the Hessian of the spread.
    assert discriminant/4 * metric**2 * t**4 / 2 == (4*c-3)/8
    return discriminant


def curl_and_products(A, Az):
    # A[internal][coordinate]. Only z derivatives can be nonzero.
    def derivative(mu, a):
        return a if mu == 2 else ZERO

    def entry(i, n):
        j, k = (i+1) % 3, (i+2) % 3
        u, v = (n+1) % 3, (n+2) % 3
        return (derivative(u, Az[i][v]) - derivative(v, Az[i][u])
                + A[j][u]*A[k][v] - A[j][v]*A[k][u])

    return [[entry(i, n) for n in AXES] for i in AXES]


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), ZERO)


def probe(alpha, beta):
    # At z=0, u'=u''=u'''=v'=v''=w=w'=0, v'''=alpha,
    # w''=beta. Spatial frame has zero first derivative.
    A = [[I if i == j else ZERO for j in AXES] for i in AXES]
    Az = [[ZERO]*3 for _ in AXES]
    Azz = [[ZERO]*3 for _ in AXES]
    Azz[0][1] = Gaussian(alpha, beta)
    Azz[1][0] = Gaussian(alpha, beta)
    N = curl_and_products(A, Az)
    # Since Az=0, no differentiated product terms remain.
    Nz = curl_and_products(Az, Azz)
    X = [[dot(a, b) for b in N] for a in N]
    Xz = [[dot(Nz[i], N[j]) + dot(N[i], Nz[j])
           for j in AXES] for i in AXES]
    assert all(X[i][j] == (ONE if i == j else ZERO)
               for i, j in product(AXES, repeat=2))
    assert sum((Xz[i][i] for i in AXES), ZERO) == ZERO
    # Hence Uz = Xz for this normalization of X.
    curv = sum((Xz[i][j] * Xz[j][i]
                for i, j in product(AXES, repeat=2)), ZERO)
    assert curv + curv == Gaussian(16*(alpha**2-beta**2), 32*alpha*beta)
    return 2*curv.imag


def scalar_constraint(vp, w_scaled):
    # Independently evaluate R, tr(K)^2 and |K|^2 in an orthonormal
    # frame for an arbitrary u', v' and w_scaled = w exp(-2u).
    for up in map(Q, range(-2, 3)):
        upp = -(3*up**2 + vp**2 + w_scaled**2) / 2
        a2_b2 = 2*upp + (up+vp)**2 + (up-vp)**2
        scalar = -2*(a2_b2 + (up+vp)*(up-vp))
        assert scalar + 9 - (3 + 2*w_scaled**2) == 6


if __name__ == '__main__':
    parameters = [Q(i, 4) for i in range(-12, 13)]
    for a, b in product(range(-5, 6), repeat=2):
        scalar_constraint(Q(a), Q(b))
        h = probe(a, b)
        admissible = [c for c in parameters if contraction(c)*h == 0]
        assert admissible == ([Q(3, 4)] if a*b else parameters)
    print("605 exact scalar constraint checks")
    print("121 spatial curvature jets, 25 discriminant parameters")
    print("Single profiles:", probe(1, 0), probe(0, 1))
    print("Mixed profiles:", probe(1, 1), probe(1, -1))
    print("Only c = 3/4 passes the nonzero mixed reading on this grid")


def potential(c):
    l0, l1, l2, l3 = c, 2*c-1, 4*c-3, 8*c-6
    E, S, B = l1**2-l0*l2, l1*l2-l0*l3, l2**2-l1*l3
    p, q, r = Q(-3, 2), Q(3, 4), Q(-1, 8)
    num = E*p+S*q+3*B*r
    den = E*(l1+l3*q)-S*(l0+l2*q)-B*(l0*p+l2*r)
    assert (num, den) == (Q(-3, 8), Q(1, 8))


if __name__ == '__main__':
    for c in parameters:
        potential(c)
    # A single hidden sign shared by three measurements.
    for outcomes in product((-1, 1), repeat=3):
        means = [Q(1, 3), Q(2, 5), Q(-1, 4)]
        def probability(m):
            return sum(product_factors(m, sign) for sign in (-1, 1))/2

        def product_factors(m, sign):
            result = Q(1)
            for y, t in zip(outcomes, m):
                result *= (1+y*sign*t)/2
            return result

        assert probability(means) == probability([-t for t in means])
    for k in range(1, 101):
        t = Q(1, k)
        noisy = (1+t, 1, 1, -t, 0, 0)
        assert sum(x*x for x in noisy)-3 == 2*t+2*t*t
        assert sum((x*x-x)**2 for x in noisy) == 2*t*t*(1+t)**2
    print("Scalar-center potential 3, shared signs and 100 quadratic noise checks")
