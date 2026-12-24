"""Independent screen, spinor, interpolation and static vacuum jet checks."""
from fractions import Fraction as F
from itertools import product
from math import comb, cos, cosh, log, prod
from random import Random


R3, R4 = range(3), range(4)
ETA = (-1, 1, 1, 1)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-y[i-2]*x[i-1] for i in R3)


def form(x, q, y):
    return sum(x[i]*q[i][j]*y[j] for i in R3 for j in R3)


def stf(rng):
    a, b, c, d, e = [rng.randint(-4, 4) for _ in range(5)]
    return ((a, b, c), (b, d, e), (c, e, -a-d))


def weyl(e, h):
    # X wedge Y = U wedge V plus spatial bivector with Hodge dual Z.
    basis = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    def pair(i, j):
        return (tuple((j == 0)*x-(i == 0)*y for x, y in zip(basis[i], basis[j])),
                cross(basis[i], basis[j]))
    w = {}
    for a, b, c, d in product(R4, repeat=4):
        x, z = pair(a, b)
        y, t = pair(c, d)
        w[a, b, c, d] = form(x, e, y)-form(z, e, t)+form(z, h, y)+form(x, h, t)
    for i, j, k, l in w:
        assert w[i, j, k, l] == -w[j, i, k, l] == w[k, l, i, j]
        assert w[i, j, k, l]+w[j, k, i, l]+w[k, i, j, l] == 0
        assert sum(ETA[z]*w[z, i, z, j] for z in R4) == 0
    return w


def coeffs(q):
    t = q[0][0]-q[1][1]
    return (t+2j*q[0][1], -4*(q[0][2]+1j*q[1][2]), 6*q[2][2],
            4*(q[0][2]-1j*q[1][2]), t-2j*q[0][1])


def val(c, a, b):
    return sum(k*a**(4-j)*b**j for j, k in enumerate(c))


def square(z):
    return (z*z.conjugate()).real


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def spin(u):
    a, b = u
    size = square(a)+square(b)
    t = 2*a.conjugate()*b
    n = (t.real, t.imag, square(a)-square(b))
    m = (a*a-b*b, 1j*(a*a+b*b), -2*a*b)
    assert dot(n, n) == size**2
    assert dot(m, m) == dot(m, n) == 0
    assert sum(square(z) for z in m) == 2*size**2
    assert cross(m, n) == tuple(1j*z*size for z in m)
    return size, n, m


def check_sky():
    rng = Random(39)
    # Gaussian integer tests. Inputs and intermediate products stay below 2^53.
    points = ((0, 1), (1, 0), (1, 1), (1, 1j), (1, -1))
    den = [prod(det(u, v) for v in points if v != u) for u in points]
    assert all(den)
    count = 0
    for _ in range(16):
        e, h = stf(rng), stf(rng)
        w = weyl(e, h)
        q = [[e[i][j]+1j*h[i][j] for j in R3] for i in R3]
        contraction = sum(ETA[i]*ETA[j]*ETA[l]*ETA[t]*v*v for (i, j, l, t), v in w.items())
        assert contraction == 8*sum(e[i][j]**2-h[i][j]**2 for i in R3 for j in R3)
        c = coeffs(q)
        assert sum(12*square(v)//comb(4, i) for i, v in enumerate(c)) == \
            48*sum(square(q[i][j]) for i in R3 for j in R3)
        for x, y, r, s in product((-1, 0, 1), repeat=4):
            a, b = complex(x, y), complex(r, s)
            if a == b == 0:
                continue
            u = a, b
            N, n, m = spin(u)
            P = val(c, a, b)
            assert P == form(m, q, m) == val(c, -a, -b)
            k = (N,)+n
            # A scaled by N. The screen component with complex second slot
            # gives the two real entries together. Four arguments each scale by N.
            A = (0,)+tuple(z.real for z in m)
            M = (0,)+m
            assert sum(v*A[i]*k[j]*M[l]*k[t] for (i, j, l, t), v in w.items()) == P*N*N
            rhs = 0
            for j, v in enumerate(points):
                m0, n0, _ = spin(v)
                assert 2*square(det(u, v)) == N*m0-dot(n, n0)
                rhs += val(c, *v)*prod(det(u, z) for z in points if z != v)*prod(den[:j]+den[j+1:])
            assert P*prod(den) == rhs
            count += 1
    print(f"Hopf, Weyl, direct screen and interpolation identities: {count} tests")


def plane_jet(f, fx, fy, fxx, fxy):
    """Curvature calculated from actual metric partials at z=0, given F jets."""
    f = F(f)
    assert f > 0
    dF = (0, fx, fy, 0)
    d2F = {(1, 1): fxx, (1, 2): fxy, (2, 1): fxy, (2, 2): -fxx}
    # Euclidean plane derivatives of u=2 log F and its prescribed normal jet.
    du = tuple(2*v/f for v in dF)
    lap_u = -2*(fx**2+fy**2)/f**2
    uzz = -lap_u/f**8
    g0 = (-f**4, f**4, f**4, f**-4)
    g1, g2 = {}, {}
    for i, j, k in product(R4, repeat=3):
        power = 4 if i != 3 else -4
        g1[i, j, k] = (i == j)*g0[i]*power*dF[k]/f
        for l in R4:
            g2[i, j, k, l] = (i == j)*g0[i]*power*(
                d2F.get((k, l), 0)/f+(power-1)*dF[k]*dF[l]/f**2)
    g2[0, 0, 3, 3] = 2*uzz*g0[0]
    g2[3, 3, 3, 3] = -2*uzz*g0[3]
    for i, j in product((1, 2), repeat=2):
        qzz = -4*lap_u*(i == j)-4*du[i]*du[j]
        g2[i, j, 3, 3] = qzz/f**4-2*uzz*g0[i]*(i == j)
    ga = {(i, j, k): (g1[i, j, k]+g1[i, k, j]-g1[j, k, i])/2
          for i, j, k in product(R4, repeat=3)}
    curv = {}
    for i, j, k, l in product(R4, repeat=4):
        h = (g2[k, j, i, l]+g2[i, l, j, k]-g2[i, k, j, l]-g2[j, l, i, k])/2
        curv[i, j, k, l] = h+sum(
            (ga[r, j, k]*ga[r, i, l]-ga[r, i, k]*ga[r, j, l])/g0[r] for r in R4)
    for i, j in product(R4, repeat=2):
        assert sum(curv[k, i, k, j]/g0[k] for k in R4) == 0
    for i, j in ((1, 2), (2, 1)):
        for sign in (-1, 1):
            def screen(a, b):
                return sum(curv[a, k, b, l]*(1 if k == l else sign)
                           for k, l in product((0, i), repeat=2))
            rhs = 6*dF[i]**2/f**2-2*d2F[i, i]/f
            assert screen(j, j)/g0[j] == rhs
            assert screen(3, 3)/g0[3] == -rhs
            assert screen(j, 3) == 0
    return curv


def check_planes():
    # Test F=1+epsilon*xy both on the axes and off them.
    eps = F(1, 3)
    count = 0
    for x, y in product(range(-2, 3), repeat=2):
        if 1+eps*x*y <= 0:
            continue
        plane_jet(1+eps*x*y, eps*y, eps*x, 0, eps)
        count += 1
    # Check F=1+Im p(x+iy) on the entire axial sample grid via p' and p''.
    stations = {-2: 3, -1: -4, 0: 0, 2: -7, 4: 5}
    for k in range(-4, 9):
        x = F(k, 2)
        p1 = p2 = F(0)
        for s, t in stations.items():
            denom = prod(s-r for r in stations if r != s)
            factors = [x-r for r in stations]+[x-r for r in stations if r != s]
            scale = F(t, 2*denom**2)
            p1 += scale*prod(factors)
            p2 += scale*sum(prod(factors[:i]+factors[i+1:]) for i in range(len(factors)))
        w = plane_jet(1, 0, p1, 0, p2)
        if x in stations:
            assert p1 == 0 and p2 == F(stations[x], 2)
            for i, j in product((1, 2, 3), repeat=2):
                assert w[i, 0, j, 0] == (stations[x] if {i, j} == {1, 2} else 0)
        count += 1
    print(f"Exact static vacuum metric jets, Ricci and both transverse axes: {count}")
    print("Independent axial tides:", *stations.values())


def check_cone():
    rng = Random(391)
    rays = [(1, 0), (0, 1), (1, 1), (1, 1j), (1, 2+1j), (1j, 1+1j)]
    count = 0
    for _ in range(6):
        e, h = stf(rng), stf(rng)
        # Compare Q and iQ, evaluating normalized null contractions in each frame.
        for spinor in rays:
            size, n, m = spin(spinor)
            N = int(size)
            k = (1,)+tuple(F(int(x), N) for x in n)
            scr = [(0,)+tuple(F(int(fn(x)), N) for x in m)
                   for fn in (lambda z: z.real, lambda z: z.imag)]
            squares = []
            for E, H in [(e, h), ([[ -t for t in row] for row in h], e)]:
                w = weyl(E, H)
                # A_k in ambient coordinates, with one index raised.
                A = [[ETA[i]*sum(w[j, b, i, d]*k[b]*k[d] for b, d in product(R4, repeat=2))
                      for j in R4] for i in R4]
                assert not any(dot(row, k) for row in A)
                def lower(x):
                    return [a*b for a, b in zip(x, ETA)]
                def step(T, x):
                    return [dot(row, x) for row in T]
                S = [[dot(lower(v), step(A, u)) for u in scr] for v in scr]
                assert S[0][0] == -S[1][1] and S[0][1] == S[1][0]
                squares.append(dot(S[0], S[0]))
                # Direct series coefficients through the fifth power of A.
                for col, u in enumerate(scr):
                    x, y = u, [int(i == col) for i in range(2)]
                    for j in range(1, 6):
                        x = step(A, x)
                        y = step(S, y)
                        assert dot(lower(k), x) == 0
                        assert [dot(lower(v), x) for v in scr] == y
                        count += 1
            assert squares[0] == squares[1]
    print(f"Cone metric powers and equal area spectra under Q to iQ: {count} screen tests")


def check_area():
    # Constant diag(1, -1) with J initially parallel, d(L)/L^4 tends to 1/6.
    for k in range(2, 6):
        length = 2**-k
        estimate = -log(cos(length)*cosh(length))/length**4
        assert abs(estimate-1/6) < .02*length**4
    print("Constant screen log-area / L^4 at L=1/32: %.6f" % estimate)


if __name__ == "__main__":
    check_sky()
    check_planes()
    check_cone()
    check_area()
