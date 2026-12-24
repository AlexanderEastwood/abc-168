"""Finite checks for onshell.md. Exact arithmetic, Python 3.9+."""
from fractions import Fraction as Q
from itertools import permutations
from math import prod

I = range(3)


def project(v):
    return tuple(x-sum(v)*Q(1, 3) for x in v)


def solve2(a, b):
    d = a[0][0]*a[1][1]-a[0][1]*a[1][0]
    assert d
    r = (a[1][1]*b[0]-a[0][1]*b[1])/d
    s = (a[0][0]*b[1]-a[1][0]*b[0])/d
    return r, s, -r-s


def state(r, kind):
    # r=(a²,ab,b²) in some order, so (product r)^(2/3) is rational.
    r = tuple(map(Q, r))
    scale = 3/sum(t*t for t in r)
    x = tuple(scale*t*t for t in r)
    if kind == 'root':
        p = tuple(2-2*sum(r)/(3*t) for t in r)
        f = 6-Q(2, 3)*scale*sum(r)**2
        h = [[(int(i == j)*sum(r)/r[i]-1)/(3*r[i]*r[j]*scale)
              for j in I] for i in I]
    else:
        g = scale*sorted(r)[1]**2
        assert g**3 == prod(x)
        p = tuple(1-g/t for t in x)
        f = 3-3*g
        h = [[g*(int(i == j)-Q(1, 3))/(x[i]*x[j])
              for j in I] for i in I]
    assert sum(x) == 3 and sum(a*b for a, b in zip(p, x)) == f
    assert all(sum(h[i][j]*x[j] for j in I) == 0 for i in I)

    # Differentiate only the two independent gradient differences.
    a = [[h[i][j]-h[i][2]-h[2][j]+h[2][2] for j in (0, 1)]
         for i in (0, 1)]
    vel = solve2(a, (p[2]-p[0], p[2]-p[1]))
    dp = tuple(sum(h[i][j]*vel[j] for j in I) for i in I)
    # Verify the full cyclic field residuals after lifting from the trace slice.
    for i in I:
        rhs = sum(x[j]*(p[j]-p[i])/3 for j in I if i != j)
        assert dp[i] == rhs == f/3-p[i]
    assert project(dp) == tuple(-t for t in project(p))

    # Vary the spatial frame. Ell²/N² and N⁴ suffice for rational checks.
    b = tuple(t/3 for t in x)
    a = Q(5, 4), Q(7, 8), Q(11, 6)
    m = prod(a)
    N4 = prod(b)/3
    L = tuple(a[i]**2*b[i]/prod(b) for i in I)
    assert N4**2*prod(L) == (m/3)**2
    assert prod(-m/t for t in a) == -m**2
    U = tuple(t-2 for t in p)
    C = tuple(U[i]**2*x[i] for i in I)
    for i in I:
        j, k = (i+1) % 3, (i+2) % 3
        electric2 = (a[i]*b[i])**2/(N4*L[i])
        magnetic2 = (a[j]*a[k])**2/(N4*L[j]*L[k])
        assert electric2 == magnetic2 == x[i]
        assert C[i] > 0 and C[i]/U[i]**2 == x[i]
    assert sum(m*b[i]*U[i]**2/C[i] for i in I)/3 == m/3
    # Minimal polynomial normalization, independently using the polynomial
    # in psi. Equations (4.15)-(4.20) of arXiv:2012.05706.
    c = Q(3, 4) if kind == 'root' else Q(1)
    L = (c, 2*c-1, 4*c-3, 8*c-6)
    psi = tuple(1/t for t in U)
    s2 = sum(psi[i]*psi[(i+1) % 3] for i in I)
    assert L[0]+L[1]*sum(psi)+L[2]*s2+L[3]*prod(psi) == 0
    h = tuple(L[1]+L[2]*(sum(psi)-t)+L[3]*prod(psi)/t for t in psi)
    H = tuple(t/prod(h) for t in h)
    alpha = sum(1-sum(p)+p[i]+c*p[(i+1) % 3]*p[(i+2) % 3]
                for i in I)/3
    v = alpha**2*prod(x)/3
    assert min(H) > 0 and alpha > 0
    assert sum(m*b[i]*U[i]**2/H[i] for i in I)/3 == m*v
    le, ls, lb = L[1]**2-L[0]*L[2], L[1]*L[2]-L[0]*L[3], L[2]**2-L[1]*L[3]
    assert ls*ls-4*le*lb == 4*c-3
    for i in I:
        assert 1/H[i] == le+ls*psi[i]+lb*psi[i]**2
        assert v*psi[i]**2*H[i] == b[i]
        assert 3*v*H[i] == C[i]
    if kind == 'det':
        w = tuple(1-t for t in p)
        assert alpha == 1/g and v == g/3
        assert prod(w) == 1 and v*prod(b) == (g/3)**4
        rates = []
        for i in I:
            assert (-dp[i])/w[i] == 3*b[i]-1
            assert (g/3)**2*b[i]/prod(b) == 1/w[i]
            rates.append((b[i]+dp[i]/(2*w[i]))/(g/3))
        if len(set(x)) == 3:
            assert len({rates[i]*rates[(i+1) % 3] for i in I}) == 3
    return project(p)


def mul(a, b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a)))


def power(w, k):
    # Coefficients of (1+w*d)^k through order two.
    return (Q(1), k*w, k*(k-1)*w*w/2)


def relaxation():
    # Directly expand the two densities' gradient differences on (1+2d,1-d,1-d).
    r, s = power(2, Q(1, 2)), power(-1, Q(1, 2))
    ir, is_ = power(2, Q(-1, 2)), power(-1, Q(-1, 2))
    root = tuple(-2*t/9 for t in mul(tuple(a+2*b for a, b in zip(r, s)),
                                       tuple(a-b for a, b in zip(ir, is_))))
    g = mul(power(2, Q(1, 3)), power(-1, Q(2, 3)))
    inv = tuple(a-b for a, b in zip(power(2, Q(-1)), power(-1, Q(-1))))
    det = tuple(-t/3 for t in mul(g, inv))
    values = []
    for z, c in ((root, Q(3, 4)), (det, Q(1))):
        assert z == (0, 1, -c)
        # Solve z(u(d))=q*z(d) through quadratic order.
        q = Q(1, 2)
        L = (q-q*q)*z[2]
        assert L == -c/4 and (3+16*L)/27 == (3-4*c)/27
        values.append(str(L))
    print("Axis response after doubling, square root and determinant:", *values)


def ratio(z):
    return sum(t**3 for t in z)**2/sum(t*t for t in z)**3


def concealment():
    samples = [state((k*k, k*(k+1), (k+1)**2), 'root') for k in (21, 29, 43)]
    samples.append(tuple(map(Q, (2, -1, -1))))
    ratios = {ratio(z) for z in samples}
    assert len(ratios) == 4 and Q(1, 6) in ratios and 0 not in ratios

    def factor(z, a):
        return sum(t**3 for t in z)**2-a*sum(t*t for t in z)**3

    for z in samples:
        for d in range(1, 10):
            x = tuple(v/d for v in z)
            a = ratio(z)
            assert factor(x, a) == 0
            # Recover the cubic jet of this degree-six polynomial by interpolation.
            for direction in ((1, -1, 0), (1, 2, -3)):
                y = [factor(tuple(u+k*v for u, v in zip(x, direction)), a)
                     for k in range(7)]
                poly, basis = (Q(0),)*4, (Q(1), Q(0), Q(0), Q(0))
                for k in range(7):
                    poly = tuple(r+y[0]*s for r, s in zip(poly, basis))
                    basis = mul(basis, (Q(-k, k+1), Q(1, k+1), 0, 0))
                    y = [b-a0 for a0, b in zip(y, y[1:])]
                square = mul(poly, poly)
                assert mul(square, square) == (0,)*4
    other = tuple(map(Q, (1, 0, -1)))
    assert prod(factor(other, r)**4 for r in ratios) > 0
    print("Hidden deformation: 4 rays, 36 samples, 72 cubic jets, distinct fifth ray")


if __name__ == "__main__":
    for kind in ('root', 'det'):
        for k in range(10, 20):
            for r in permutations((k*k, k*(k+1), (k+1)**2)):
                state(r, kind)
        assert state((1, 1, 1), kind) == (0, 0, 0)
    print("122 homogeneous event checks: field equations, real volume, coframe")
    print("Minimal polynomial volumes and 60 anisotropic determinant metrics checked")
    relaxation()
    concealment()



def canonical():
    for d in (Q(101, 100), Q(11, 10), Q(6, 5)):
        a = (Q(2), Q(3), Q(5))
        m = prod(a)
        w = (d, Q(1), 1/d)
        g = 3/sum(1/z for z in w)
        Nhat = g/(3*m)
        b = [g/(3*z) for z in w]
        B = [-m/t for t in a]
        E = [m*z/t for t, z in zip(a, w)]
        assert sum(b) == 1 and prod(B) == -prod(E) == -m*m
        for i in range(3):
            assert -B[i]*E[i] == w[i]*m*m/a[i]**2
            assert Nhat*prod(E)/E[i] == a[i]*b[i]
            Ep = (g-w[i])*m/a[i] + (1-b[i])*E[i]
            assert -Nhat*2*prod(B)/a[i] == Ep == 2*b[i]*E[i]
    print("Determinant model: canonical constraint, spatial metric and both evolutions")


if __name__ == '__main__':
    canonical()



def four_dimensional():
    count = 0
    for k in range(10, 21):
        a, b = Q(k+1, k), Q(k+2, k+1)
        for x in permutations((a, b, 1/(a*b))):
            s = sum(x)
            assert prod(x) == 1
            dx = [(s-3*t)*t for t in x]
            H = [(s-t)/2 for t in x]
            dH = [(sum(dx)-t)/2 for t in dx]
            R00 = -sum(d+h*h for d, h in zip(dH, H))
            T00 = sum((d/t)**2 for d, t in zip(dx, x))
            V = sum(1/t for t in x)
            assert R00-T00/4 == -V
            for i in range(3):
                j, l = (i+1)%3, (i+2)%3
                Rii = dH[i]+sum(H)*H[i]
                Tii = -2*(x[j]-x[l])**2/prod(x)
                assert Rii-Tii/4 == V
                assert 4*(R00+Rii) == 4*(x[j]-x[l])**2+6*(x[i]-x[j])*(x[i]-x[l])
                if x[i] in (max(x), min(x)):
                    assert R00+Rii > 0
            count += 1
    print(count, "anisotropic metrics: full effective Ricci equation and non-Einstein test")


if __name__ == "__main__":
    four_dimensional()


def laurent_bianchi():
    """Coefficient identities for the determinant example in paper/Bianchi-I.tex.

    Real Laurent polynomials in the positive a_i. The connection A = i a
    has its imaginary unit factored out. No numerical sample points.
    """
    one = (0, 0, 0)

    class L(dict):
        def __init__(self, z):
            super().__init__({u: Q(v) for u, v in z.items() if v}
                             if isinstance(z, dict) else {one: Q(z)} if z else {})

        def __add__(self, other):
            z = dict(self)
            for u, v in L(other).items():
                z[u] = z.get(u, 0)+v
            return L(z)

        __radd__ = __add__

        def __neg__(self):
            return L({u: -v for u, v in self.items()})

        def __sub__(self, other):
            return self + (-other)

        def __rsub__(self, other):
            return -self + other

        def __mul__(self, other):
            z = {}
            for u, v in self.items():
                for w, c in L(other).items():
                    j = tuple(b+d for b, d in zip(u, w))
                    z[j] = z.get(j, 0)+v*c
            return L(z)

        __rmul__ = __mul__

        def inv(self):
            assert len(self) == 1
            (u, v), = self.items()
            return L({tuple(-b for b in u): 1/v})

        def prime(self):
            out = L(0)
            for u, v in self.items():
                for i in I:
                    w = tuple(e-3*int(j == i) for j, e in enumerate(u))
                    out += L({w: v*u[i]/3})
            return out

    a = [L({tuple(int(i == j) for j in I): 1}) for i in I]
    z = [b*b*b for b in a]
    m = prod(a)
    x = [m*t.inv() for t in z]
    w = [t.inv() for t in x]
    E = [b*b for b in a]
    B = [-m*b.inv() for b in a]
    N = (3*m).inv()
    dens = N*m.inv()
    lengths2 = [E[i]*x[i] for i in I]
    assert prod(w) == L(1) and prod(E)+prod(B) == L(0)
    assert prod(lengths2) == m*m and N*m == L(Q(1, 3))

    def dot(p):
        return p.prime()*N.inv()

    rate = [dot(r)*r.inv()*Q(1, 2) for r in lengths2]
    S = sum(x)
    V = sum(x[i]*x[(i+1) % 3] for i in I)
    R00 = -sum(dot(h)+h*h for h in rate)
    T00 = sum((dot(t)*t.inv())*(dot(t)*t.inv()) for t in x)
    assert R00 == T00*Q(1, 4)-V
    for i in I:
        j, k = (i+1) % 3, (i+2) % 3
        # Canonical equations and q q^{ii}.
        assert a[i].prime() == dens*prod(E)*E[i].inv()
        assert E[i].prime() == -2*dens*prod(B)*a[i].inv()
        assert -E[i]*B[i]*lengths2[i] == m*m
        # D_A B_aux, spatial component of B_aux, and i B_aux^2/2.
        time = [w[r]*a[r].prime() for r in I]  # coefficient of -i
        assert E[i].prime() == a[j]*time[k]+a[k]*time[j]
        assert E[i] == -w[i]*B[i] and E[i]*time[i] == w[i]*Q(1, 3)
        # Both components of curvature in the orthonormal coframe.
        assert a[i].prime()*a[i].prime() == N*N*lengths2[i]*x[i]
        assert B[i]*B[i] == lengths2[j]*lengths2[k]*x[i]
        assert dot(x[i]) == (S-3*x[i])*x[i]
        assert 2*rate[i] == S-x[i]
        Rii = dot(rate[i])+sum(rate)*rate[i]
        Tii = -2*(x[j]-x[k])*(x[j]-x[k])*E[i]*lengths2[i].inv()*w[j]*w[k]
        assert Rii == V+Tii*Q(1, 4)
        assert 4*(R00+Rii) == (4*(x[j]-x[k])*(x[j]-x[k])
                               +6*(x[i]-x[j])*(x[i]-x[k]))
    print("Determinant Bianchi I: exact Laurent identities in three variables")


if __name__ == "__main__":
    laurent_bianchi()
