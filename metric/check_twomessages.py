"""Exact series and finite certificates for two-message spin recovery."""
from fractions import Fraction as Q
from math import isqrt

N = 6


class Series:
    """Rational polynomial modulo beta**(N+1)."""
    def __init__(self, coeff):
        if isinstance(coeff, (Q, int)):
            coeff = [coeff]
        self.c = tuple(map(Q, coeff)) + (Q(0),) * (N+1-len(coeff))
        assert len(self.c) == N+1

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Series) else Series(x)

    def __add__(self, other):
        return Series([a+b for a, b in zip(self.c, self.coerce(other).c)])

    __radd__ = __add__

    def __neg__(self):
        return Series([-x for x in self.c])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        a, b = self.c, self.coerce(other).c
        return Series([sum(a[k]*b[j-k] for k in range(j+1))
                       for j in range(N+1)])

    __rmul__ = __mul__

    def __truediv__(self, other):
        a, b = self.c, self.coerce(other).c
        r = []
        for j in range(N+1):
            r.append((a[j]-sum(r[k]*b[j-k] for k in range(j)))/b[0])
        return Series(r)

    def root(self, x0):
        r = [Q(x0)]
        assert r[0] > 0 and r[0]*r[0] == self.c[0]
        for j in range(1, N+1):
            r.append((self.c[j]-sum(r[k]*r[j-k] for k in range(1, j)))
                     / (2*r[0]))
        out = Series(r)
        assert (out*out).c == self.c
        return out

    def at(self, x):
        return sum(a*x**i for i, a in enumerate(self.c))


def equations(A, f, h):
    t = Series([0, 1])
    s = t*t
    rho = (1-s).root(1)
    T = 1-t*h-s*A/2
    L = 1-s*(T+s*A)
    B = (A*L).root(Q(1, 2))
    U = 1-s*A-T/2
    V = s*f+B-T/2
    W = 2*rho+t*s*f-t*(B+T/2)
    Y = f-A/2
    F = V*W-t*U*U
    G = 2*rho*Y+t*s*Y*Y-t*h*h
    BA = (L-s*s*A/2)/(2*B)
    Bh_over_t = s*A/(2*B)
    FA = (BA+s/4)*W-t*V*(BA-s/4)+3*t*s*U/2
    Fh_over_t = (Bh_over_t+Q(1, 2))*W-t*V*(Bh_over_t-Q(1, 2))-t*U
    H = -2*h*FA+(rho+t*s*Y)*Fh_over_t
    # Compare with the original unsquared-data determinant tests.
    a, d, b, S = s*s*A, s*T, s*B, s
    R = t*rho
    E = R+s*s*f
    assert (b*b-a*(1-a-d)).c == Series(0).c
    assert ((L+E-1+S)*(a+E-S)-(R-b)*(R-b)-t*s*F).c == Series(0).c
    assert ((L+E-1+S)*(d+E-S)-R*R-t*s*s*G).c == Series(0).c
    return F, G, H


def expand():
    A, f, h = [Series(Q(1, d)) for d in (4, 8, 4)]
    for j in range(1, N+1):
        x, y, z = [p.c[j] for p in equations(A, f, h)]
        # Invert the constant Jacobian on the negative residual.
        u = -x/2
        v = (u-y)/2
        w = (2*u+z)/4
        mono = Series([0]*j+[1])
        A, f, h = A+u*mono, f+v*mono, h+w*mono
    assert all(not any(p.c) for p in equations(A, f, h))
    assert f.c[:2] == (Q(1, 8), Q(1, 32))
    for label, p in zip(('A', 'f', 'h'), (A, f, h)):
        print(label, 'coefficients from order 0 to', N, ':', *p.c)
    return A, f, h


def verify_launches(series):
    count = 0
    for den in (32, 64, 128, 256):
        t = Q(2*den, den*den+1)
        S, R = t*t, t*Q(den*den-1, den*den+1)
        assert R*R == S*(1-S)
        A, f, h = (p.at(t) for p in series)
        a, d = S*S*A, S-S*S*A/2-S*t*h
        L = 1-a-d
        scale = 10**40
        b = Q(isqrt(int(a*L*scale**2)), scale)
        assert a > 0 and d > 0 and L > 0 and 0 < b < R
        assert b*b <= a*L < (b+Q(1, scale))**2
        E = R+S*S*(f+t**(N+1))
        for i in range(11):
            u = Q(i, 10*den)
            p, q = (1-u*u)/(1+u*u), 2*u/(1+u*u)
            assert p*p+q*q == 1 and q*q <= S
            for j in range(-10, 11):
                v = Q(j, 10)
                x, y = (1-v*v)/(1+v*v), 2*v/(1+v*v)
                assert x*x+y*y == 1
                # Real Bell block M+E*I-qq^T in three coordinates.
                u0, u1, u2 = L+E-p*p, a+E-q*q*x*x, d+E-q*q*y*y
                r01, r02, r12 = x*(b-p*q), -y*p*q, -q*q*x*y
                assert u0 > 0 and u0*u1 > r01*r01
                det = (u0*u1*u2 + 2*r01*r02*r12 - u0*r12*r12
                       - u1*r02*r02 - u2*r01*r01)
                assert det > 0
                count += 1
    print(count, "rational Bell inequalities including all corner tests")
    print("Rational candidate errors use R + beta^4 (f_truncated + beta^7)")


if __name__ == '__main__':
    verify_launches(expand())
